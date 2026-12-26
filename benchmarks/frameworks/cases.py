# Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
"""The systems of the framework benchmarks (#80), each in two forms that have to mean the same.

1. The command line of its C++QED executable (benchmarks/frameworks/cppqed), which builds the system from the
   framework's elements.
2. A model: the Hamiltonian, the jump operators, the observables and the initial state as sums of products of small
   matrices, one factor for each subsystem at most. The drivers of the other frameworks build their operators from
   it with their own tensor products, so none of them has conventions of its own to get wrong.

That the two forms are the same system is not assumed: the executable writes its operators out as matrices
(--dumpOperators), and every driver compares what it built with them, element by element, before anything is timed.

Conventions, which are those of C++QED:
- a state has the index of axis 0 as its fast one: the flat index is i0 + d0*(i1 + d1*(i2 + ...));
- H is the Hermitian Hamiltonian, and a jump operator J has its rate in it: the master equation is
  dρ/dt = -i[H,ρ] + Σ (JρJ† - ½{J†J,ρ});
- kappa and gamma are the decay rates of the amplitudes, so J = sqrt(2 kappa) a;
- a drive is H = i(eta a† - eta* a), a detuning H = -delta a†a, a coupling H = i(g* σa† - g σ†a) with the lowering σ.

Only the standard library is used here.
"""
import cmath
import math

# ── small matrices: sparse, as dictionaries {(row, column): value} ────────────────────────────────────────────────────


def lowering(d):
    """a of a mode of d levels: <n|a|n+1> = sqrt(n+1)."""
    return {(n, n + 1): math.sqrt(n + 1) for n in range(d - 1)}


def dagger(m):
    return {(j, i): complex(v).conjugate() for (i, j), v in m.items()}


def product(a, b):
    res = {}
    columns = {}
    for (k, j), v in b.items():
        columns.setdefault(k, []).append((j, v))
    for (i, k), u in a.items():
        for j, v in columns.get(k, ()):
            res[i, j] = res.get((i, j), 0) + u * v
    return {ij: v for ij, v in res.items() if v != 0}


def diagonal(values):
    return {(k, k): v for k, v in enumerate(values) if v != 0}


def ketbra(i, j):
    """|i><j|"""
    return {(i, j): 1.}


# functions of the position of a particle that are finite Fourier series, as {n: c_n} for Σ c_n e^{inKx}

def mode_function(kind, n):
    """sin(nKx), cos(nKx), and the running waves e^{inKx} (plus) and e^{-inKx} (minus), as particle::modeFunction has them."""
    return {'sin': {n: -.5j, -n: .5j}, 'cos': {n: .5, -n: .5}, 'plus': {n: 1.}, 'minus': {-n: 1.}}[kind]


def function_product(f, g):
    res = {}
    for m, a in f.items():
        for n, b in g.items():
            res[m + n] = res.get(m + n, 0) + a * b
    return {n: c for n, c in res.items() if abs(c) >= 1e-15}


def function_conj(f):
    return {-n: complex(c).conjugate() for n, c in f.items()}


def function_operator(f, dim):
    """The operator of a function on a momentum grid of dim points: e^{inKx} takes the grid point j to j+n."""
    return {(j + n, j): c for n, c in f.items() for j in range(dim) if 0 <= j + n < dim}


# ── a model ───────────────────────────────────────────────────────────────────────────────────────────────────────────

class Model:
    """Sums of products of local operators. A local operator belongs to one axis; a term has at most one for an axis."""

    def __init__(self, dims):
        self.dims = list(dims)
        self.local = {}      # name -> (axis, matrix)
        self.hamiltonian = []  # [coefficient, [names]]
        self.jumps = []      # (label, [[coefficient, [names]]])
        self.observables = []  # (name, complex?, [[coefficient, [names]]])
        self.state = [None] * len(dims)

    def op(self, name, axis, matrix):
        assert all(0 <= i < self.dims[axis] and 0 <= j < self.dims[axis] for i, j in matrix), name
        if name in self.local:
            assert self.local[name] == (axis, matrix), name
        self.local[name] = (axis, matrix)
        return name

    def _term(self, coefficient, names):
        axes = [self.local[n][0] for n in names]
        assert len(set(axes)) == len(axes), names
        return [complex(coefficient), list(names)]

    def h(self, coefficient, *names):
        if coefficient != 0:
            self.hamiltonian.append(self._term(coefficient, names))

    def jump(self, label, coefficient, *names):
        if coefficient != 0:
            self.jumps.append((label, [self._term(coefficient, names)]))

    def observe(self, name, *names, is_complex=False):
        self.observables.append((name, is_complex, [self._term(1., names)]))

    def initial(self, axis, amplitudes):
        assert len(amplitudes) == self.dims[axis]
        norm = math.sqrt(sum(abs(v) ** 2 for v in amplitudes))
        self.state[axis] = [complex(v) / norm for v in amplitudes]

    @property
    def dimension(self):
        return math.prod(self.dims)

    def columns(self):
        """How many numbers each observable is in the output: a complex one is its real and its imaginary part."""
        return [2 if c else 1 for _, c, _ in self.observables]

    def json(self):
        c = lambda z: [complex(z).real, complex(z).imag]
        terms = lambda ts: [[c(coefficient), names] for coefficient, names in ts]
        return {
            'dims': self.dims,
            'local': {name: {'axis': axis, 'entries': [[i, j, *c(v)] for (i, j), v in sorted(matrix.items())]}
                      for name, (axis, matrix) in self.local.items()},
            'H': terms(self.hamiltonian),
            'c_ops': [{'label': label, 'terms': terms(ts)} for label, ts in self.jumps],
            'e_ops': [{'name': name, 'complex': is_complex, 'terms': terms(ts)} for name, is_complex, ts in self.observables],
            'psi0': [[c(v) for v in amplitudes] for amplitudes in self.state],
        }


def cnum(z):
    """A complex number as a C++QED option takes it."""
    z = complex(z)
    return f'({z.real!r},{z.imag!r})'


# ── the subsystems, as C++QED's elements define them ──────────────────────────────────────────────────────────────────

def coherent(alpha, N):
    """The amplitudes e^{-|α|²/2} α^n/sqrt(n!) below the cutoff, as mode::coherent has them for n < 171."""
    alpha = complex(alpha)
    if alpha == 0:
        return [1.] + [0.] * (N - 1)
    amplitudes = [cmath.exp(-abs(alpha) ** 2 / 2 + n * cmath.log(alpha) - math.lgamma(n + 1) / 2) for n in range(N)]
    assert N <= 171 or abs(amplitudes[171]) < 1e-30, 'from 171 quanta on C++QED takes an approximation of the factorial: this state reaches up there'
    return amplitudes


def add_mode(m, axis, tag, N, delta, eta, kappa, kerr=0., nTh=0., alpha=0.):
    """Mode.h: H = -δ a†a + ω_K a†a†aa + i(η a† - η* a), the jumps sqrt(2κ(n_th+1)) a and sqrt(2κ n_th) a†."""
    a = lowering(N)
    ad = dagger(a)
    n = product(ad, a)
    A, AD, NN = m.op('a' + tag, axis, a), m.op('adag' + tag, axis, ad), m.op('n' + tag, axis, n)
    m.h(-delta, NN)
    if kerr:
        m.h(kerr, m.op('kerr' + tag, axis, product(product(ad, ad), product(a, a))))
    eta = complex(eta)
    m.h(1j * eta, AD)
    m.h(-1j * eta.conjugate(), A)
    if kappa:
        m.jump('photon loss', math.sqrt(2 * kappa * (nTh + 1)), A)
        if nTh:
            m.jump('photon gain', math.sqrt(2 * kappa * nTh), AD)
    m.initial(axis, coherent(alpha, N))
    return A, AD, NN


def observe_mode(m, axis, tag):
    """What mode::expectationValues streams: photon number, its square, and <a>."""
    n = m.local['n' + tag][1]
    m.observe('photon number' + tag, 'n' + tag)
    m.observe('photon number square' + tag, m.op('nn' + tag, axis, product(n, n)))
    m.observe('ladder operator' + tag, 'a' + tag, is_complex=True)


def mode_args(mod, N, delta, eta, kappa, kerr=0., nTh=0., alpha=0.):
    res = ['--cutoff' + mod, N, '--delta' + mod, repr(float(delta)), '--eta' + mod, cnum(eta), '--kappa' + mod, repr(float(kappa))]
    if kerr:
        res += ['--omegaKerr' + mod, repr(float(kerr))]
    if nTh:
        res += ['--nTh' + mod, repr(float(nTh))]
    if alpha:
        res += ['--init' + mod, cnum(alpha)]
    return res


def add_qubit(m, axis, tag, delta, eta, gamma_m, gamma_p=0., gamma_phi=0., psi1=0.):
    """Qbit.h: |1> is the upper state, σ = |0><1|. H = -δ|1><1| + i(η σ† - η* σ); the jumps sqrt(2γ-) σ, sqrt(2γ+) σ†, sqrt(2γφ)(|0><0| - |1><1|)."""
    S, SD = m.op('s' + tag, axis, ketbra(0, 1)), m.op('sdag' + tag, axis, ketbra(1, 0))
    P0, P1 = m.op('p0' + tag, axis, ketbra(0, 0)), m.op('p1' + tag, axis, ketbra(1, 1))
    m.h(-delta, P1)
    eta = complex(eta)
    m.h(1j * eta, SD)
    m.h(-1j * eta.conjugate(), S)
    m.jump('loss', math.sqrt(2 * gamma_m), S)
    m.jump('gain', math.sqrt(2 * gamma_p), SD)
    if gamma_phi:
        m.jump('dephasing', math.sqrt(2 * gamma_phi), m.op('sz' + tag, axis, {(0, 0): 1., (1, 1): -1.}))
    psi1 = complex(psi1)
    m.initial(axis, [math.sqrt(1 - abs(psi1) ** 2), psi1])
    return S, SD


def observe_qubit(m, axis, tag):
    """What qbit::expectationValues streams: the population of the lower state, and <σ> = ρ10."""
    m.observe('population0' + tag, 'p0' + tag)
    m.observe('polarization' + tag, 's' + tag, is_complex=True)


def add_levels(m, axis, tag, deltas, drives, decays, amplitudes):
    """MultiLevel.h: H = -Σ δ_k|k><k| + i Σ (η|j><i| - η*|i><j|) over the drives (i,j,η); a jump sqrt(2γ)|i><j| for each decay (i,j,γ)."""
    L = len(deltas)
    sigma = lambda i, j: m.op(f's{i}{j}{tag}', axis, ketbra(i, j))
    for k, delta in enumerate(deltas):
        m.h(-delta, m.op(f'p{k}{tag}', axis, ketbra(k, k)))
    for i, j, eta in drives:
        eta = complex(eta)
        m.h(1j * eta, sigma(j, i))
        m.h(-1j * eta.conjugate(), sigma(i, j))
    for i, j, gamma in decays:
        m.jump('decay', math.sqrt(2 * gamma), sigma(i, j))
    m.initial(axis, amplitudes)
    assert len(amplitudes) == L
    return sigma


def transitions(ts):
    """A list of transitions as a C++QED option takes it."""
    return ','.join(f'({i},{j},{cnum(v) if isinstance(v, complex) else repr(float(v))})' for i, j, v in ts) or 'none'


def couple(m, sigma, sigmaDagger, A, AD, g):
    """JaynesCummings.h: H = i(g* σa† - g σ†a)."""
    g = complex(g)
    m.h(1j * g.conjugate(), sigma, AD)
    m.h(-1j * g, sigmaDagger, A)


# ── the systems ───────────────────────────────────────────────────────────────────────────────────────────────────────

class Case:
    """A system at one size.

    system, size      what it is called in the results: the system, and the value of what is scanned
    executable        of C++QED, in the build directory's benchmarks/frameworks/cppqed
    args              its physical parameters and initial state
    pictures          the options that set the picture of each subsystem
    model             the same system for the other frameworks
    T                 the length of the run, in units of 1/kappa
    closed            the reference from a closed formula, t -> the values of the observables; None: a run at a tight tolerance
    """

    def __init__(self, system, size, executable, args, pictures, model, T, closed=None, note=''):
        self.system, self.size, self.executable, self.pictures, self.model, self.T, self.closed, self.note = \
            system, size, executable, pictures, model, T, closed, note
        self.args = [str(a) for a in args]

    @property
    def name(self):
        return f'{self.system}-{self.size}'

    def picture_args(self, picture):
        return [x for option in self.pictures for x in (option, picture)]


def cavity(N, T=5., delta=-1., kappa=1., filling=8, kerr=0.):
    """A driven, damped mode from the vacuum. The drive is set for N/filling photons in the steady state.

    Without a Kerr term the state stays coherent whenever the jumps come: α(t) = (η/z)(1 - e^{-zt}) with z = κ - iδ,
    and this closed formula is the reference. The cutoff is eight times the steady-state photon number (the
    transient overshoots by a tenth), so that the formula holds for the truncated mode as well: for the master
    equation to rounding, and for a trajectory to 5e-9 at a cutoff of 32, less above. (A jump empties the top level
    of a truncated coherent state, and jumps in quick succession one more level each: this is why a trajectory needs
    the room. At a cutoff of 16 the formula is off by 1e-5, so the scan starts at 32.)
    """
    z = complex(kappa, -delta)
    eta = z * math.sqrt(N / filling)
    m = Model([N])
    m.observe('norm')
    add_mode(m, 0, '', N, delta, eta, kappa, kerr)
    observe_mode(m, 0, '')

    def closed(t):
        alpha = eta / z * (1 - cmath.exp(-z * t))
        n = abs(alpha) ** 2
        return [1., n, n * n + n, alpha.real, alpha.imag]

    return Case('kerr' if kerr else 'cavity', N, 'bench_cavity', mode_args('', N, delta, eta, kappa, kerr), ['--picture'], m, T,
                None if kerr else closed)


def jaynes_cummings(N, T=5., kappa=1., gamma=.5, filling=4):
    """A qubit and a mode on resonance with each other and with the drive of the mode, from the ground state.

    Coupling and drive are equal, g = η, which is above the threshold η = g/2 from where on the field grows as in an
    empty cavity (the breakdown of the photon blockade); both are set so that the steady state holds about N/filling
    photons: (η/κ)²(1 - (g/2η)²) = N/filling.
    """
    g = eta = kappa * math.sqrt(N / filling / .75)
    m = Model([2, N])
    m.observe('norm')
    S, SD = add_qubit(m, 0, 'q', 0., 0., gamma)
    A, AD, _ = add_mode(m, 1, 'm', N, 0., eta, kappa)
    couple(m, S, SD, A, AD, g)
    observe_qubit(m, 0, 'q')
    observe_mode(m, 1, 'm')
    args = ['--deltaq', 0, '--gamma_mq', repr(gamma), *mode_args('m', N, 0., eta, kappa), '--g', cnum(g)]
    return Case('jaynes-cummings', N, 'bench_jaynes_cummings', args, ['--pictureq', '--picturem'], m, T)


# The two systems of the time-evolution benchmarks of QuantumOptics.jl (github.com/qojulia/QuantumOptics.jl-benchmarks,
# and Fig. 6 of Krämer et al., Comput. Phys. Commun. 227, 109 (2018)), with their parameters, in C++QED's conventions.
# There the cutoff is scanned with everything else fixed, so the levels that the scan adds are not populated.

def qo_cavity(N, T=10.):
    """timeevolution_*_cavity: H = Δc a†a + η(a + a†) with Δc = 0.2, η = 1.5, the jump a at the rate κ = 1, from the coherent state α0 = 0.3 - 0.5i.

    In C++QED's conventions: δ = -Δc, the drive -iη, and κ/2 as the decay rate of the amplitude. The steady state has
    7.8 photons, so the smallest cutoffs of the scan truncate it: the reference is a run, not the closed formula.
    """
    delta, eta, kappa, alpha0 = -.2, -1.5j, .5, .3 - .5j
    m = Model([N])
    m.observe('norm')
    add_mode(m, 0, '', N, delta, eta, kappa, alpha=alpha0)
    observe_mode(m, 0, '')
    return Case('qo-cavity', N, 'bench_cavity', mode_args('', N, delta, eta, kappa, alpha=alpha0), ['--picture'], m, T)


def qo_jaynes_cummings(N, T=10.):
    """timeevolution_*_jaynescummings: H = ωc a†a + ωa σz/2 + g(a†σ- + aσ+) with ωa = ωc = 1, g = 2; the jumps a, a† and σ-
    at the rates κ(1+n_th), κ n_th and γ with κ = 0.5, n_th = 0.75, γ = 0.1; from the vacuum and (|up> + |down>)/sqrt(2).

    In C++QED's conventions: the detunings -1, the coupling ig, and half of each rate. The constant -ωa/2 is left out.
    """
    g, kappa, nTh, gamma, psi1 = 2j, .25, .75, .05, math.sqrt(.5)
    m = Model([2, N])
    m.observe('norm')
    S, SD = add_qubit(m, 0, 'q', -1., 0., gamma, psi1=psi1)
    A, AD, _ = add_mode(m, 1, 'm', N, -1., 0., kappa, nTh=nTh)
    couple(m, S, SD, A, AD, g)
    observe_qubit(m, 0, 'q')
    observe_mode(m, 1, 'm')
    args = ['--deltaq', -1, '--gamma_mq', repr(gamma), '--initq', cnum(psi1), *mode_args('m', N, -1., 0., kappa, nTh=nTh), '--g', cnum(g)]
    return Case('qo-jaynes-cummings', N, 'bench_jaynes_cummings', args, ['--pictureq', '--picturem'], m, T)


def atoms_cavity(M, N=12, T=10., kappa=1., gamma=.25, g=1.5, anharmonicity=-12., eta=2., stagger=.75):
    """M driven three-level atoms, ladders of the levels 0, 1, 2, in a lossy cavity: the dimension is 3^M N.

    The drive and the mode couple to both transitions of each atom, to the upper one with sqrt(2) times the strength,
    and each transition decays, as for a weakly anharmonic oscillator (a transmon). Mode, drive and the lower
    transition of atom 0 are resonant; level 2 is off the ladder by the anharmonicity, and atom i is detuned by
    i·stagger more, so that the atoms are not interchangeable. The atoms emit into the mode, which holds one or two
    photons at most; a trajectory has a jump every half unit of time or so.
    """
    deltas = [0., 0., -anharmonicity]
    drives = [(0, 1, complex(eta)), (1, 2, complex(math.sqrt(2) * eta))]
    couplings = [(0, 1, complex(g)), (1, 2, complex(math.sqrt(2) * g))]
    decays = [(0, 1, gamma), (1, 2, 2 * gamma)]
    start = [1., 0., 0.]
    m = Model([3] * M + [N])
    m.observe('norm')
    sigmas = [add_levels(m, i, f'_{i}', [d + i * stagger * k for k, d in enumerate(deltas)], drives, decays, start) for i in range(M)]
    A, AD, _ = add_mode(m, M, 'm', N, 0., 0., kappa)
    for sigma in sigmas:
        for i, j, coupling in couplings:
            couple(m, sigma(i, j), sigma(j, i), A, AD, coupling)
    for i in range(M):
        for k in range(3):
            m.observe(f'population{k}_{i}', f'p{k}_{i}')
    observe_mode(m, M, 'm')
    args = ['--deltasa', ','.join(repr(d) for d in deltas), '--etasa', transitions(drives), '--gammasa', transitions(decays),
            '--inita', '(1,0),(0,0),(0,0)', '--gs', transitions(couplings), '--stagger', repr(stagger), *mode_args('m', N, 0., 0., kappa)]
    return Case('atoms', M, f'bench_atoms{M}_cavity', args, ['--picturea', '--picturem'], m, T)


def particle_cavity(fin, N=8, T=2., kappa=1., delta=-1., eta=1.5, omrec=.05, U0=-2., x0=.25, hot=8):
    """A particle on a grid of 2^fin momenta in the standing wave of a driven, lossy cavity: U0 a†a cos²(Kx).

    The wave packet starts on the slope of a well, with a width in momentum of an eighth of the grid's half width, so
    that a finer resolution in position is used, not only paid for: the dimension is 2^fin N.
    """
    P = 1 << fin
    sigK = P / 2 / hot  # the width of |ψ(k)|², which is 1/(2 sig) for the width sig of |ψ(x)|²
    sig = 1 / (2 * sigK)
    f = mode_function('cos', 1)
    m = Model([N, P])
    m.observe('norm')
    A, AD, NN = add_mode(m, 0, 'm', N, delta, eta, kappa)
    ks = [j - P / 2 for j in range(P)]
    m.h(omrec, m.op('kk', 1, diagonal([k * k for k in ks])))
    m.h(U0, NN, m.op('ff', 1, function_operator(function_product(function_conj(f), f), P)))
    # particle::wavePacket: a Gaussian of the variance 1/(4 sig²) in momentum, with the phase of the position x0·π
    m.initial(1, [cmath.exp(complex(-(sig * k) ** 2, -k * x0 * math.pi)) for k in ks])
    observe_mode(m, 0, 'm')
    m.observe('momentum', m.op('k', 1, diagonal(ks)))
    m.observe('momentum square', 'kk')
    m.observe('exp(2iKx)', m.op('e2', 1, function_operator({2: 1.}, P)), is_complex=True)
    args = [*mode_args('m', N, delta, eta, kappa), '--finp', fin, '--omrecp', repr(omrec), '--x0p', repr(x0), '--sigp', repr(sig),
            '--Unot', repr(U0), '--modeCav', 'cos', '--kCav', 1]
    return Case('particle', fin, 'bench_particle_cavity', args, ['--picturem', '--picturep'], m, T)


# ── the suites: which sizes each kind of evolution runs at ───────────────────────────────────────────────────────────

def suite(name):
    """For each system: its description, what is scanned, and the cases for the state vector and for the density operator."""
    smoke = name == 'smoke'
    scan = lambda full, small: small if smoke else full
    return [
        {'system': 'cavity', 'scanned': 'cutoff', 'title': 'A driven, damped mode',
         'vector': [cavity(N) for N in scan([32, 64, 128, 256, 512, 1024, 2048], [32])],
         'matrix': [cavity(N) for N in scan([32, 64, 128, 256, 512], [32])]},
        {'system': 'kerr', 'scanned': 'cutoff', 'title': 'A driven, damped mode with a Kerr nonlinearity',
         'vector': [cavity(N, kerr=.5) for N in scan([32, 64, 128, 256, 512, 1024, 2048], [16])],
         'matrix': [cavity(N, kerr=.5) for N in scan([32, 64, 128, 256, 512], [16])]},
        {'system': 'jaynes-cummings', 'scanned': 'cutoff', 'title': 'A qubit in a driven cavity (Jaynes-Cummings)',
         'vector': [jaynes_cummings(N) for N in scan([16, 32, 64, 128, 256, 512, 1024, 2048], [8, 16])],
         'matrix': [jaynes_cummings(N) for N in scan([16, 32, 64, 128, 256, 512], [8])]},
        {'system': 'atoms', 'scanned': 'atoms', 'title': 'Driven three-level atoms in a cavity',
         'vector': [atoms_cavity(M, N=scan(12, 8)) for M in scan([1, 2, 3, 4, 5, 6], [1, 2])],
         'matrix': [atoms_cavity(M, N=scan(12, 8)) for M in scan([1, 2, 3, 4], [1])]},
        {'system': 'particle', 'scanned': 'fin', 'title': 'A particle moving in a driven cavity',
         'vector': [particle_cavity(fin) for fin in scan([5, 6, 7, 8, 9, 10], [3, 4])],
         'matrix': [particle_cavity(fin) for fin in scan([5, 6, 7], [3])]},
        {'system': 'qo-cavity', 'scanned': 'cutoff', 'title': 'The cavity of the QuantumOptics.jl benchmarks: the cutoff grows, the photon number doesn’t',
         'vector': [qo_cavity(N) for N in scan([50, 100, 200, 500, 1000, 2000], [20])],
         'matrix': [qo_cavity(N) for N in scan([10, 20, 40, 80, 150, 300, 600], [20])]},
        {'system': 'qo-jaynes-cummings', 'scanned': 'cutoff', 'title': 'The Jaynes-Cummings system of the QuantumOptics.jl benchmarks: the cutoff grows, the photon number doesn’t',
         'vector': [qo_jaynes_cummings(N) for N in scan([50, 100, 200, 500, 1000, 2000], [10])],
         'matrix': [qo_jaynes_cummings(N) for N in scan([5, 10, 20, 40, 80, 160, 320], [10])]},
    ]
