// Copyright András Vukics 2006–2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
#pragma once

#include "Archive.h"
#include "CommentingStream.h"
#include "ODE.h"
#include "Subnormals.h"
#include "TemporalDataPoint.h"
#include "Version.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <deque>
#include <filesystem>
#include <fstream>
#include <limits>
#include <optional>
#include <ranges>
#include <stdexcept>



namespace cppqedutils {


template <typename T> concept time_keeper = requires (const T& t) { { getTime(t) } -> std::convertible_to<double>; };

template <typename T> concept adaptive_time_keeper = adaptive_timestep_keeper<T> && time_keeper<T>;


// single adaptive step of at most deltaT
template <typename T>
concept adaptive_steppable = adaptive_time_keeper<T> && requires (T&& t, double deltaT) { { step(t,deltaT) } -> std::convertible_to<LogTree>; };



/// advances for exactly time `deltaT`, and returns the logs of the steps that have one (e.g. a quantum jump)
auto advance(adaptive_steppable auto& traj, double deltaT)
{
  json::array res;
  double endTime=getTime(traj)+deltaT;
  while (double dt=endTime-getTime(traj)) {
    LogTree log=step(traj,dt);
    if (std::size(log)) res.push_back(log) ;
  }
  return std::size(res) ? LogTree{{"advance",res}} : LogTree{};
}


namespace trajectory {


// the basic trajectory concept
template <typename T>
concept uniform_step = adaptive_time_keeper<T> &&  logger<T> && requires (T&& t, double deltaT)
  {
    { advance(t,deltaT) } -> std::convertible_to<LogTree>;
    { temporalDataPoint(t) } -> temporal_data_point;
  };

template <typename T>
concept adaptive = uniform_step<T> && adaptive_steppable<T>;


template <typename T, typename Archive>
concept archiving = requires (T&& t, Archive& ar) {
  { stateIO(t,ar) } -> std::convertible_to<Archive&>;
  // { readFromArrayOnlyArchive(t,ar) } -> std::convertible_to<Archive&>;
  // this latter only holds for iarchives, so we should split the concept into input/output archiving if we want to include this
};


enum struct StreamFreqType {DT_MODE=0, DC_MODE=1};

enum struct RunLengthType {T_MODE=0, NDT_MODE=1};


/// advances up to exactly time `t` \copydetails advance
LogTree advanceTo(uniform_step auto& traj, double t) { return advance(traj,t-getTime(traj)); }


/// Bit 0: stream the intro, 1: stream the outro, 2: stream the log underway, 3: serialize the first state
/** As a string of four digits, as `--streamSwitch` takes it, bit 0 is the rightmost one (#46). */
using StreamSwitch = std::bitset<4>;


/// Whether `t` is a multiple of `Dt`, within rounding
inline bool onGrid(double t, double Dt)
{
  const double x=t/Dt;
  return std::abs(x-std::round(x)) <= 1e-9+4*std::numeric_limits<double>::epsilon()*std::abs(x);
}

/// The index k of the last multiple k·Dt that is not after `t`; a time within rounding of a multiple counts as that multiple
inline long gridIndex(double t, double Dt)
{
  const double x=t/Dt;
  return long( onGrid(t,Dt) ? std::round(x) : std::floor(x) );
}


/// Parameters of run() control
/** This could be more finely grained by factoring out autoStopping-control, but the present solution should be sufficient for most puposes */
template <typename BASE = Empty>
struct Pars : BASE
{
  double T; ///< endtime of the run
  unsigned dc;
  double Dt;
  size_t NDt; ///< number of deltaT intervals in \link trajectory::Trajectory::run deltaT-mode\endlink
  std::string ofn, initialFileName;
  
  int precision=6;

  StreamSwitch streamSwitch;

  unsigned sdf;

  double
    autoStopEpsilonRel, ///< relative precision for autostopping
    autoStopEpsilonAbs; ///< absolute precision for autostopping (everything below is not considered)

  unsigned autoStopRepetition; ///< the run stops at a streamed line that agrees with each of this many lines before it – 0 means no autostopping
  
  Pars(popl::OptionParser& op) : BASE{op}
  {
    using ::parameters::_;
    add(op,"Trajectory",
     _("T","Simulated time",1.,T),
     _("dc","Number of steps between two streamings",10,dc),
     _("Dt","Timestep between two streamings",.1,Dt),
     _("NDt","Number of steps in Dt mode",0,NDt),
     _("o","Output file name for Trajectory, when empty, cout","",ofn),
     _("initialFileName","Trajectory initial file name","",initialFileName),
     _("precision","General precision of output",6,precision),
     _("streamSwitch","four digits, from left to right: serialize 1st state, stream log underway, stream outro, stream intro",StreamSwitch("1011"),streamSwitch),
     _("sdf","State output frequency",0,sdf),
     _("autoStopEpsilonRel","Autostop: the relative tolerance within which streamed values count as the same",ode::epsRelDefault,autoStopEpsilonRel),
     _("autoStopEpsilonAbs","Autostop: the absolute tolerance, for values around zero",ode::epsAbsDefault,autoStopEpsilonAbs),
     _("autoStopRepetition","Autostop: the run stops at a streamed line that agrees with each of this many lines before it (0: never)",0,autoStopRepetition)
    );

    dcOption_=op.get_option<popl::Value<unsigned>>("dc");
    DtOption_=op.get_option<popl::Value<double>>("Dt");
    NDtOption_=op.get_option<popl::Value<size_t>>("NDt");
  }

  /// The number of ODE steps between two streamings: nonzero means dc mode, zero Dt mode (#45)
  /**
   * `--dc` has a nonzero default, so on its own it would override `--Dt` and `--NDt`, as it did. An interval given on
   * the command line therefore selects Dt mode. Given together with a nonzero `--dc`, it is a contradiction, and the
   * run stops. Where the parameters are set in the code, without a command line, the value of `dc` decides.
   */
  unsigned streamingSteps() const
  {
    const auto given = [] (const auto& option) {return option && option->is_set();};
    const bool intervalGiven = given(DtOption_) || given(NDtOption_);
    if (intervalGiven && given(dcOption_) && dc)
      throw std::invalid_argument("--dc (streaming after a number of steps) is given together with --Dt or --NDt (streaming at intervals of time): choose one");
    return intervalGiven ? 0 : dc;
  }

  /// Whether the command line asks for dc mode: for a trajectory that has no steps to count, as an ensemble
  bool stepsAskedFor() const {return dcOption_ && dcOption_->is_set() && dc;}

private:
  std::shared_ptr<const popl::Option> dcOption_, DtOption_, NDtOption_; // to tell what the command line gave from what has its default

};


/// A heuristic determination of the inital timestep from the highest frequency of a physical system.
inline double initialTimeStep(double highestFrequency) {return 1./(10.*highestFrequency);}
  

/// Type-erased aggregate of information about a trajectory-state archive
/**
 * \par Rationale
 * Each archive is self-contained, so that it contains its own metadata.
 * Then, the state files can eventually even be split into several archives, each containing a single self-contained state.
 */
struct SerializationMetadata
{ 
  explicit SerializationMetadata(std::string type=UNSPECIFIED, std::string id=UNSPECIFIED, int r=0)
    : rank(r), typeID(type), trajectoryID(id) {};
  
  bool operator==(const SerializationMetadata&) const = default;
  
  int rank=0;
  std::string typeID=UNSPECIFIED, trajectoryID=UNSPECIFIED;

  int protocolVersion=0;  

  inline static const std::string UNSPECIFIED = "Unspecified" ;
  inline static const std::string ARRAY_ONLY = "ArrayOnly" ;

private:
  friend class boost::serialization::access;
  template<class Archive>
  void serialize(Archive& ar, const unsigned int) {ar & protocolVersion & rank & typeID & trajectoryID;}

};


template <uniform_step Trajectory>
struct MakeSerializationMetadata;


struct StoppingCriterionReachedException {};



template <typename T, typename TRAJ>
concept observer = uniform_step<TRAJ> && requires (T&& t, const TRAJ& traj) { t(temporalDataPoint(traj)); };

/// Stops a run when what it streams doesn’t change any more (#60)
/**
 * The run stops at the first streamed line that agrees with each of the `autoStopRepetition` lines before it: every value
 * within `|a−b| ≤ epsAbs + epsRel·max(|a|,|b|)`, a complex value compared as such (agreeTDP). A repetition of 0 switches
 * this off.
 *
 * The whole window is compared, not its average: a value that oscillates passes through its average twice in a
 * period, and a line that happens to fall there would stop the run.
 *
 * What it means that lines agree depends on what is streamed, and how often. Lines close in time agree without any
 * steady state, so this is for Dt mode, with an interval over which the system would change. A single quantum-jump
 * trajectory comes to rest only where it has no more jumps to make; the average of an ensemble and the master
 * equation do in their steady state, the former up to its fluctuations.
 */
template<temporal_data_point TDP>
class AutostopHandlerGeneric
{
public:
  AutostopHandlerGeneric(double autoStopEpsilonRel, double autoStopEpsilonAbs, unsigned autoStopRepetition)
    : autoStopEpsilonRel_{autoStopEpsilonRel}, autoStopEpsilonAbs_{autoStopEpsilonAbs}, autoStopRepetition_{autoStopRepetition} {}

  void operator()(const TDP& tdp)
  {
    if (!autoStopRepetition_) return;

    if (lines_.size()==autoStopRepetition_) {
      if (std::ranges::all_of(lines_, [&] (const TDP& earlier) {return agreeTDP(earlier,tdp,autoStopEpsilonRel_,autoStopEpsilonAbs_);} ))
        throw StoppingCriterionReachedException{};
      lines_.pop_front();
    }

    lines_.push_back(tdp);
  }

private:
  const double autoStopEpsilonRel_, autoStopEpsilonAbs_;
  const unsigned autoStopRepetition_;

  std::deque<TDP> lines_; ///< the last lines streamed, at most `autoStopRepetition_` of them

};


/// An observer that does nothing: for a run that must not stop by itself, whatever `--autoStopRepetition` says
inline auto observerNoOp = [] (const auto&) {};


template<temporal_data_point TDP>
using DataStream=std::list<std::tuple<double,double,TDP>>;



/// Opens a file with the given filename for reading and returns an associated std::istream object.
/**
 * If C++QED is compiled with compression support (boost iostreams library needed), then
 * the statefile can be in bzip2-format, the returned istream will handle this automatically.
 *
 * If the file cannot be opened, an exception is raised.
 */
std::shared_ptr<std::istream> openStateFileReading(const std::string &filename);


/// Opens a file with the given filename for writing (appending) and returns an associated std::ostream object.
/**
 * If C++QED is compiled with compression support (boost iostreams library needed), then
 * the statefile can be in bzip2-format, the returned ostream will handle this automatically.
 * If the file does not yet exist, bzip2 is used if supported.
 *
 * If the file cannot be opened, an exception is raised.
 */
std::shared_ptr<std::ostream> openStateFileWriting(const std::string &filename, const std::ios_base::openmode mode=std::ios_base::app);


/// TODO: Read/WriteState and read/writeViaSStream are perhaps not necessary anymore if the interface to numpy is done with JSON
template <archiving<iarchive> Trajectory>
struct ReadState
{
  static iarchive& _(Trajectory& traj, iarchive& iar)
  {
    SerializationMetadata sm;
    iar & sm;
    if (sm.trajectoryID==SerializationMetadata::ARRAY_ONLY) return readFromArrayOnlyArchive(traj,iar);
    else {
      if (sm != MakeSerializationMetadata<Trajectory>::_()) throw std::runtime_error("Trajectory mismatch in cppqedutils::trajectory::ReadState");
      return stateIO(traj,iar);
    }
  }
};


template <archiving<oarchive> Trajectory>
struct WriteState
{
  static oarchive& _(Trajectory& traj, // cannot be const, because traj.stateIO is non-const
                     oarchive& oar)
  {
    return stateIO(traj, oar & MakeSerializationMetadata<Trajectory>::_());
  }  
};


/// What readStateFile() found in a state file
struct StateFileContent
{
  size_t records; ///< the number of complete state records
  std::uintmax_t end, ///< where the last complete record ends
                 size; ///< the size of the file: larger than `end` if a record was cut short
};


/// Reads the records of a state file one after the other, leaving the trajectory in the state of the last complete one
/**
 * A record is its length as text, followed by that many bytes of a binary archive. A last record that was cut short
 * (by a job killed while writing it) is not deserialized: the trajectory stays in the state of the record before it (#48).
 */
template<archiving<iarchive> Trajectory>
StateFileContent readStateFile(Trajectory& traj, const std::string& fileName)
{
  using namespace std;
  const auto ifs{openStateFileReading(fileName)};

  StateFileContent res{0,0,0};
  ifs->seekg(0,ios_base::end); res.size=ifs->tellg(); ifs->seekg(0);

  for (streamsize n; (*ifs>>n) && n>0; ) {
    if (const auto pos=ifs->tellg(); pos<0 || uintmax_t(n)>res.size-uintmax_t(pos)) break; // the record is cut short
    string buffer(n,'\0');
    if (ifs->read(buffer.data(),n).gcount()!=n) break;
    istringstream iss(buffer,ios_base::binary);
    iarchive stateArchive(iss);
    ReadState<Trajectory>::_(traj,stateArchive);
    ++res.records; res.end=ifs->tellg();
  }

  return res;
}


template<archiving<oarchive> Trajectory>
void writeViaSStream(Trajectory& traj, // cannot be const, because traj.stateIO is non-const
                     std::shared_ptr<std::ostream> ofs)
{
  using namespace std;
  if (ofs) {
    ostringstream oss(ios_base::binary);
    oarchive stateArchive(oss);
    WriteState<Trajectory>::_(traj,stateArchive);
    {
      const string& buffer=oss.str();
      *ofs<<buffer.size(); ofs->write(&buffer[0],buffer.size());
      ofs->flush(); // a checkpoint that stays in the buffer is lost with the job (#48)
    }
  }
}


/// What alignTrajectoryFileWithState() found in the output of an earlier run
struct TrajectoryFileAlignment
{
  std::string firstTime; ///< the time in the first data line, where the trajectory started
  std::optional<std::string> reached; ///< the time in the last data line, if lines were cut off
};


/// Makes the trajectory output of an earlier run end where the state restored from its state file stands (#43)
/**
 * The output is flushed line by line, the state only when it is saved, so the output of a killed job is usually ahead
 * of the last saved state. The data line that belongs to the restored state is found by its first two columns, `time`
 * and `dtDid` as streamed with `precision`. Whatever follows that line is cut off: the continued run computes it again.
 *
 * \throw std::runtime_error if no data line belongs to the state, or more than one does:
 * continuing would then repeat or skip a part of the trajectory
 */
TrajectoryFileAlignment alignTrajectoryFileWithState(const std::string& trajectoryFileName, double time, double dtDid, int precision);


// template <typename T, typename TRAJ>
// concept data_streamer = uniform_step<TRAJ> && requires (T&& t, const TRAJ& traj, std::ostream& os) {
//   { t(traj,os) } -> std::convertible_to<decltype(temporalDataPoint(traj))> ;
// };


// ChatGPT’s solution for the formatting:
// #include <format>
//
// int main() {
//     double value = 123.456789;
//     int precision = 5; // Total number of significant digits
//     bool can_be_negative = false; // Change to true if the value can be negative
//
//     // Calculate the maximal possible width
//     int max_exponent_digits = 2; // E.g., for 1.23e+05, exponent is +05, thus 2 digits
//     int total_width = precision + 2 + max_exponent_digits; // 1 for the decimal point, 1 for 'e'
//     if (can_be_negative) {
//         total_width += 1; // 1 for the negative sign
//     }
//
//     // Format the number with fixed precision and scientific notation
//     std::string formatted_value = std::format("{:>{}.{}e}", value, total_width, precision - 1);
//
//     std::cout << "Formatted value: [" << formatted_value << "]" << std::endl;
//
//     return 0;
// }

/// TODO: factor out and unify observer, datastreamer (precision), calculation of TDP, return of DataStream, stateStream during run into a single OBSERVER
/// + the number of steps can be logged directly within the run function
/// (this is not true since this function uses the advance function for non-uniform step trajectories)
/// then, for quantum trajectories, the expectation_values can be stored in an observer (only once even for Ensemble)
/// OK, but then it again becomes questionnable what the added value of trajectories are

/// The most general run function
template < RunLengthType RLT, StreamFreqType SFT, uniform_step TRAJ >
requires ( ( SFT==StreamFreqType::DT_MODE || adaptive<TRAJ> ) && ( RLT==RunLengthType::T_MODE || SFT==StreamFreqType::DT_MODE ) )
auto
run(TRAJ&& traj, ///< the trajectory to run
    std::conditional_t<bool(RLT),size_t,double> length, ///< length of run
    std::conditional_t<bool(SFT),size_t,double> streamFreq, ///< interval between two \link Trajectory::stream streamings\endlink
    unsigned stateStreamFreq, ///< number of \link Trajectory::stream streamings\endlink between two \link Trajectory::writeState state streamings\endlink
    const std::string& trajectoryFileName, ///< name of the output file for \link Trajectory::stream streams\endlink — if empty, stream to standard output
    const std::string& initialFileName, ///< name of file containing initial condition state for the run
    int precision, ///< governs the overall precision (number of digits) of outputs in \link Trajectory::stream streamings\endlink
    StreamSwitch streamSwitch, bool doStreaming, ///< If false, all trajectory output is redirected to a null-stream
    bool returnStreamedArray, ///< If true, the streamed array is stored and returned by the function
    observer<TRAJ> auto&& observer)
{
  auto streamWrapper=[&] (std::ostream& os) {
    auto tdp{temporalDataPoint(traj)};
    streamTDP(tdp, os<<getTime(traj)<<" "<<getDtDid(traj)<<"\t")<<std::endl; // Note: endl flushes the buffer
    return tdp;
  };

  using namespace std;

  DataStream<decltype(temporalDataPoint(traj))> res;
  
  ////////////////////////////////////////////////
  // Determining i/o streams, eventual state input
  ////////////////////////////////////////////////

  const string stateFileName{trajectoryFileName+".state"};

  optional<string> outputReached; // set if the output of the earlier run was ahead of its last saved state

  // The time at which the trajectory started, also when this run continues an earlier one: in NDt mode, the length of
  // the run counts from here, so that a run resubmitted with the same arguments ends at the same time (#47)
  double timeOfStart=getTime(traj);

  // A run continues an earlier one if its trajectory file exists and is not empty. It then needs the state the earlier
  // run saved, and the output has to end where that state stands: otherwise the run would silently start again from
  // the initial condition, or repeat a part of the trajectory (#43).
  const bool
    streamToFile=(trajectoryFileName!=""),
    continuing= [&] {
      if (trajectoryFileName!="") {
        const bool outputExists = [&] {
          ifstream trajectoryFile{trajectoryFileName.c_str()};
          return trajectoryFile.is_open() && (trajectoryFile.peek(), !trajectoryFile.eof());
        }();
        if (outputExists) {
          const auto content{readStateFile(traj,stateFileName)};
          if (!content.records) throw runtime_error("Cannot continue "+trajectoryFileName+": it holds output, but "+stateFileName
            +" holds no complete state to continue from (a run with --sdf 0 saves its state only at its end, so it leaves none when it is killed)."
            +" Remove "+trajectoryFileName+" to start again from the initial condition.");
          const auto alignment{alignTrajectoryFileWithState(trajectoryFileName,getTime(traj),getDtDid(traj),precision)};
          outputReached=alignment.reached; timeOfStart=stod(alignment.firstTime);
          if (content.end<content.size) filesystem::resize_file(stateFileName,content.end); // a record cut short: new ones must not follow it
          return true;
        }
      }
      if (initialFileName!="") {
        if (!readStateFile(traj,initialFileName).records) throw runtime_error("No complete state in the initial file "+initialFileName);
        timeOfStart=getTime(traj);
      }
      return false;
    }();

  // In Dt mode the trajectory is streamed at the multiples of Dt, each calculated as k·Dt. Adding Dt up instead, as it
  // used to be, collects rounding errors, so that a run stopped at a time T and continued went on from T exactly, on a
  // grid a few units in the last place off that of a run never stopped; and ten times 0.1 fell short of 1, which
  // gave a last step of 1e-16 and a second line at the same time (#96).
  // The run ends at T, or at the multiple of Dt that T is within rounding. In NDt mode it ends `length` intervals
  // after the start of the trajectory, of which an earlier run may have done some (#47).
  const double timeToReach = [&] () -> double {
    if constexpr (SFT==StreamFreqType::DC_MODE) return length;
    else if constexpr (RLT==RunLengthType::T_MODE) return onGrid(length,streamFreq) ? gridIndex(length,streamFreq)*streamFreq : length;
    else {
      const long now=gridIndex(getTime(traj),streamFreq), intervalsLeft=std::max(0l, long(length)-(now-gridIndex(timeOfStart,streamFreq)));
      return (now+intervalsLeft)*streamFreq;
    }
  }();
  
  if (timeToReach && timeToReach<=getTime(traj)) return res;

  struct : std::streambuf { int overflow(int c) override { return c; } } nullBuffer;

  const auto outstream{
    doStreaming ? (
      streamToFile ?
      static_pointer_cast<ostream>(make_shared<ofstream>(trajectoryFileName.c_str(),ios_base::app)) :
      shared_ptr<ostream>(&cout,[](auto*){}) // since cout is a system-wide object, this should be safe
      ) : make_shared<ostream>(&nullBuffer)
  }; // regulates the deletion policy
  
  if (outstream->fail()) throw runtime_error("Trajectory stream opening error: "+trajectoryFileName);
  
  ostream& os=*outstream; os<<setprecision(precision);

  CommentingStream logStream{outstream}; logStream<<setprecision(precision);
  
  ///////////////////////
  // Writing introduction
  ///////////////////////

  if (streamSwitch[0]) {
    if (!continuing) { // TODO: all this could perhaps be fused into a single json object
      if (parsedCommandLine!="") logStream<<parsedCommandLine<<endl<<endl;
      logStream<<versionHelper()<<"Subnormal numbers are "<<(subnormalsAreFlushed() ? "" : "not ")<<"flushed to zero"<<endl<<endl<<logIntro(traj)
        <<endl<<"Key to data:\nTrajectory\n 1. time\n 2. dtDid\n"<<jsonizeTDP_labels( temporalDataPoint(traj) )
        <<endl<<endl<<"Run Trajectory up to time "<<timeToReach
        <<" -- Stream period: "<<streamFreq<< (SFT==StreamFreqType::DT_MODE ? "" : " timestep") <<endl<<endl;
    }
    else {
      logStream<<"Continuing from time "<<getTime(traj)<<" up to time "<<timeToReach;
      if (outputReached) logStream<<" (the output had reached time "<<*outputReached<<": what followed the last saved state is computed again)";
      logStream<<endl;
    }
  }

  if (!timeToReach) {streamWrapper(os); return res;}

  //////////////////////////////
  // Mid section: the actual run
  //////////////////////////////

  // A new run starts a new state file: records left by an earlier run with the same output name must not be continued from (#43)
  const std::shared_ptr<ostream> ofs = !streamToFile ? std::make_shared<ofstream>()
                                                     : openStateFileWriting(stateFileName, continuing ? ios_base::app : ios_base::trunc);

  bool
    stateSaved=false,  // signifies whether the state has already been saved for the actual time instant of the trajectory
    tdpStreamed=false; // signifies whether the temporal data point has already been streamed ”

  try {

    for (long count=0, stateCount=0; getTime(traj)<timeToReach; ++count) {

      if (count) {
        // advance trajectory
        LogTree lt;
        if constexpr (SFT==StreamFreqType::DC_MODE) {lt=step(traj,length-getTime(traj));}
        else {
          // to the next multiple of Dt, or to the end of the run if that comes first (#96)
          const double target=std::min((gridIndex(getTime(traj),streamFreq)+1)*streamFreq,timeToReach);
          lt=advance(traj,target-getTime(traj));
          // The difference is exact unless the trajectory starts off the grid, far below the target; then the sum
          // can miss the target by a unit in the last place, and one more step of that size gets there
          while (getTime(traj)!=target) advance(traj,target-getTime(traj));
        }
        if (streamSwitch[2] && size(lt)) logStream<<lt<<endl;
        stateSaved=tdpStreamed=false;
      }

      if (!count || [&] {
        if constexpr (SFT==StreamFreqType::DT_MODE) return true;
        else return !(count%streamFreq); // here, we still use a lambda because this doesn’t compile if streamFreq is double
      }() ) {

        if (
            stateStreamFreq && 
            !(stateCount%stateStreamFreq) && 
            (stateCount || (streamSwitch[3] && !continuing))
           )
        {
          writeViaSStream(traj,ofs);
          stateSaved=true;
        }
        ++stateCount;

        if (count || !continuing) {
          tdpStreamed=true;
          auto streamReturn{streamWrapper(os)};
          if (returnStreamedArray) res.emplace_back(getTime(traj),getDtDid(traj),streamReturn);
          observer(streamReturn);
        }
      }
    } // end of main for loop

  } catch (const StoppingCriterionReachedException& except) {logStream<<"Stopping criterion has been reached"<<endl;}
  
  if (!tdpStreamed) streamWrapper(os); // Stream at the end instant if stream has not happened yet

  //////////////////////////////////////////
  // Logging on end, saving trajectory state
  //////////////////////////////////////////
  
  if (streamSwitch[1]) logStream<<"OUTRO: "<<logOutro(traj)<<endl;
  if (!stateSaved) writeViaSStream(traj,ofs);
  
  return res;
  
}


} // trajectory


/// Dispatcher \related Adaptive
/**
 * Since in addition to the Trajectory interface, Adaptive has also the capability to be propagated over a \link Adaptive::step single adaptive timestep\endlink,
 * it is possible to count the individual ODE steps. Running in dc-mode means that a fixed number of adaptive steps are performed between each streaming.
 * Hence, we get denser streamings in time when the timestep is small, that is, when the important things are happening in the dynamics.
 *
 * NDt-mode: runs for a certain number of time intervals deltaT \related Trajectory
 *
 * <b>Rationale:</b> This version of `run` exists to avoid the eventual tiny timestep at the end of the run that might occur with
 * \link Trajectory::run the above version\endlink.
 * This is because e.g. in the case of `deltaT=0.1`, `time=1`, adding up `0.1` ten times numerically does not result in exactly `1`.
 * 
 * For a demonstration, compare the output of
 *
 *     examples/HarmonicOscillatorComplex --dc 0 --Dt 0.1 --T 1
 *
 * with
 *
 *     examples/HarmonicOscillatorComplex --dc 0 --Dt 0.1 --NDt 10
 *
 *
 * - Runs in dc mode if trajectory::Pars::streamingSteps is nonzero: by default, and when `--dc` alone is given
 * - in deltaT mode otherwise: when `--Dt` or `--NDt` is given, or `--dc 0`
 * - a trajectory that is not adaptive (an ensemble) runs in deltaT mode, and `--dc` on its command line stops the run
 *
 * The observer `ah` is called with each temporal data point that is streamed.
 *
 * \note ParsRun::NDt takes precedence over ParsRun::T. In NDt mode the intervals count from the start of the trajectory,
 * so a run resubmitted with the same arguments ends at the same time (#47)
 * 
 */
template<typename AH, trajectory::uniform_step TRAJ, typename PB> requires trajectory::observer<AH,TRAJ>
auto run(TRAJ&& traj, const trajectory::Pars<PB>& p, AH&& ah, bool doStreaming=true, bool returnStreamedArray=false)
{
  using namespace trajectory;
  if constexpr (adaptive<TRAJ>) {
    if (const unsigned dc=p.streamingSteps()) return trajectory::run<RunLengthType::T_MODE,StreamFreqType::DC_MODE>(
      traj,p.T,dc,p.sdf,p.ofn,p.initialFileName,p.precision,p.streamSwitch,doStreaming,returnStreamedArray,ah);
    else if (!p.Dt) throw std::runtime_error("Nonzero dc or Dt required in trajectory::run");
  }
  else if (p.stepsAskedFor())
    throw std::invalid_argument("--dc counts the steps of a single trajectory, and this one (an ensemble) has none to count: it streams at intervals of time, --Dt or --NDt");
  if (!p.Dt) throw std::runtime_error("Nonzero Dt required in trajectory::run");
  if (p.NDt) return trajectory::run<RunLengthType::NDT_MODE,StreamFreqType::DT_MODE>(
    traj,p.NDt,p.Dt,p.sdf,p.ofn,p.initialFileName,p.precision,p.streamSwitch,doStreaming,returnStreamedArray,ah);
  else return trajectory::run<RunLengthType::T_MODE,StreamFreqType::DT_MODE>(
    traj,p.T,p.Dt,p.sdf,p.ofn,p.initialFileName,p.precision,p.streamSwitch,doStreaming,returnStreamedArray,ah);
}


/// Without an observer, the run stops by itself if `--autoStopRepetition` asks for it (trajectory::AutostopHandlerGeneric)
template<trajectory::uniform_step TRAJ, typename PB>
auto run(TRAJ&& traj, const trajectory::Pars<PB>& p, bool doStreaming=true, bool returnStreamedArray=false)
{
  return run(traj,p,trajectory::AutostopHandlerGeneric<decltype(temporalDataPoint(traj))>(p.autoStopEpsilonRel,p.autoStopEpsilonAbs,p.autoStopRepetition),
             doStreaming,returnStreamedArray);
}


} // cppqedutils

