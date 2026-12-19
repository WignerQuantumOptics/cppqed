// Copyright András Vukics 2006–2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
#include "Trajectory.h"

#include <fstream>


using namespace std;


struct StateFileOpeningException : runtime_error
{
  StateFileOpeningException(const string& filename) : runtime_error("State file opening error: "+filename) {}
};


shared_ptr<istream> cppqedutils::trajectory::openStateFileReading(const string &filename)
{
  shared_ptr<ifstream> ifs = make_shared<ifstream>(filename, ios_base::binary);
  if (!ifs->is_open()) throw StateFileOpeningException(filename);
  return ifs;
}

shared_ptr<ostream> cppqedutils::trajectory::openStateFileWriting(const string &filename, const ios_base::openmode mode)
{
  shared_ptr<ofstream> ofs = make_shared<ofstream>(filename, mode | ios_base::binary);
  if (!ofs->is_open()) throw StateFileOpeningException(filename);
  return ofs;
}


cppqedutils::trajectory::TrajectoryFileAlignment cppqedutils::trajectory::alignTrajectoryFileWithState(const string& trajectoryFileName, double time, double dtDid, int precision)
{
  // a data line starts as run() streams it: time, a space, dtDid, a tab
  const string lineStart = [&] { ostringstream oss; oss<<setprecision(precision)<<time<<" "<<dtDid<<"\t"; return oss.str(); }();

  size_t matches=0;
  uintmax_t pos=0, // the end of the line just read
            cut=0, // the end of the data line that belongs to the state
            lastComplete=0; // the end of the last line that ends in a newline
  bool dataAfterCut=false;
  string firstTime, lastTime;

  {
    ifstream file{trajectoryFileName, ios_base::binary};
    for (string line; getline(file,line); ) {
      const bool complete=!file.eof(); // the last line of a killed job may be cut short
      pos+=line.size()+complete;
      if (complete) lastComplete=pos;
      if (line.empty() || line[0]=='#') continue; // comments: the introduction, logs, the outro
      if (complete && line.starts_with(lineStart)) {++matches; cut=pos; dataAfterCut=false;}
      else dataAfterCut=true;
      lastTime=line.substr(0,line.find_first_of(" \t"));
      if (firstTime.empty()) firstTime=lastTime;
    }
  }

  const string intro{"Cannot continue "+trajectoryFileName+": the state in "+trajectoryFileName+".state is at time "+lineStart.substr(0,lineStart.find(' '))},
               outro{" Remove "+trajectoryFileName+" to start again from the initial condition."};

  if (!matches) throw runtime_error(intro+", but the output has no data line at that time and timestep"
    +(lastTime.empty() ? "" : " (its last one is at time "+lastTime+")")
    +". The state may come from another run, or the output was written with another --precision."+outro);

  if (matches>1) throw runtime_error(intro+", and "+to_string(matches)+" data lines of the output are at that time and timestep,"
    +" so it cannot be told where the output should go on. A higher --precision keeps the lines apart."+outro);

  if (dataAfterCut) {filesystem::resize_file(trajectoryFileName,cut); return {firstTime,lastTime};}

  if (lastComplete<pos) filesystem::resize_file(trajectoryFileName,lastComplete); // a comment cut short: new lines must not be glued to it

  return {firstTime,nullopt};
}
