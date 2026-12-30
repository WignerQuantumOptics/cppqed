# Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
"""The model of a job as scipy.sparse matrices, and their comparison with C++QED's (#80).

For the drivers of the frameworks that live in Python: QuTiP takes the small matrices from here and makes the tensor
products itself; Qiskit Dynamics, which has no operators of its own, takes the full ones.

The flat index of a state has the index of axis 0 as its fast one. numpy.kron(A, B) has the index of B as the fast
one, so the factor of axis 0 comes last in the products below.
"""
import math

import numpy as np
import scipy.sparse as sp

import protocol


def local(model, name):
    """A local operator of the model: a matrix of the dimension of its axis."""
    entry = model['local'][name]
    d = model['dims'][entry['axis']]
    rows = [e[0] for e in entry['entries']]
    columns = [e[1] for e in entry['entries']]
    values = [complex(e[2], e[3]) for e in entry['entries']]
    return sp.csr_matrix((values, (rows, columns)), shape=(d, d), dtype=complex)


def full(model, terms):
    """Σ coefficient × the product of the local operators of a term, in the whole space."""
    dims = model['dims']
    D = math.prod(dims)
    total = sp.csr_matrix((D, D), dtype=complex)
    for (re, im), names in terms:
        on = {model['local'][name]['axis']: local(model, name) for name in names}
        product = sp.identity(1, dtype=complex, format='csr')
        for axis in reversed(range(len(dims))):
            product = sp.kron(product, on.get(axis, sp.identity(dims[axis], dtype=complex, format='csr')), format='csr')
        total = total + complex(re, im) * product
    return total.tocsr()


def product_state(model):
    psi = np.ones(1, dtype=complex)
    for amplitudes in model['psi0']:  # each further axis is the slower index
        psi = np.kron(np.array([complex(re, im) for re, im in amplitudes]), psi)
    return psi


def read_state(path, dimension):
    psi = np.fromfile(path, dtype=np.complex128)
    if psi.size != dimension:
        raise ValueError(f'{path} holds {psi.size} amplitudes, not {dimension}')
    return psi


def generator(H, c_ops):
    """K = -iH - ½ΣJ†J, which is what C++QED writes out."""
    K = -1j * sp.csr_matrix(H)
    for J in c_ops:
        J = sp.csr_matrix(J)
        K = K - .5 * (J.conj().T @ J)
    return K


def check(model, H, c_ops, psi0, path):
    """The largest deviation of each operator from the one that C++QED wrote out. H and c_ops: anything that scipy.sparse.csr_matrix takes.

    Of an element, on the scale of the largest element of the operator where that is above 1.
    """
    reference = protocol.read_operators(path)
    if reference['dims'] != model['dims']:
        return {'ok': False, 'why': f"dimensions {reference['dims']} in the file, {model['dims']} in the model"}
    D = math.prod(model['dims'])

    def matrix(elements):
        rows, columns = zip(*elements) if elements else ((), ())
        return sp.csr_matrix((list(elements.values()), (rows, columns)), shape=(D, D), dtype=complex)

    def deviation(a, b):
        difference = abs(sp.csr_matrix(a) - b)
        scale = max(1., float(abs(b).max())) if b.nnz else 1.
        return (float(difference.max()) if difference.nnz else 0.) / scale

    res = {'K': deviation(generator(H, c_ops), matrix(reference['K'])), 'J': [], 'labels': [label for label, _ in reference['J']],
           'psi0': float(np.max(np.abs(np.asarray(psi0).ravel() - np.array(reference['psi']))))}
    if len(reference['J']) != len(c_ops):
        return {**res, 'ok': False, 'why': f"{len(reference['J'])} jump operators in the file, {len(c_ops)} in the model"}
    res['J'] = [deviation(J, matrix(elements)) for J, (_, elements) in zip(c_ops, reference['J'])]
    res['ok'] = bool(max([res['K'], res['psi0'], *res['J']]) <= protocol.CHECK_TOLERANCE)
    return res


def ensemble(values, jumps):
    """What a driver returns of trajectories: values[trajectory][instant][number] -> their mean and its standard error."""
    values = np.asarray(values, dtype=float)
    n = values.shape[0]
    jumps = np.asarray(jumps, dtype=float)
    spread = lambda x: (x.std(axis=0, ddof=1) / math.sqrt(n)) if n > 1 else np.zeros(x.shape[1:])
    return {'values': values.mean(axis=0).tolist(), 'sem': np.asarray(spread(values)).tolist(), 'trajectories': int(n),
            'jumps': float(jumps.mean()), 'jumps_sem': float(spread(jumps))}
