#pragma once
#ifndef GHF_SERIAL_MULTI_CONTROL_H
#define GHF_SERIAL_MULTI_CONTROL_H
#include "serial_multi_build.h"
#include <fstream>
#include <iostream>
#include <string>

namespace ghf
{

class Serial_Multi_SL
{
    // serial control Save & Load
  public:
    void save(SingleP &SP, std::string filename)
    {
        std::ofstream ofs(filename);
        // save data to archive
        boost::archive::binary_oarchive oa(ofs);
        // write class instance to archive
        oa << SP;
    }
    void save(DoubleP &DP, std::string filename)
    {
        std::ofstream ofs(filename);
        // save data to archive
        boost::archive::binary_oarchive oa(ofs);
        // write class instance to archive
        oa << DP;
    }
    void save(TripleP &TP, std::string filename)
    {
        std::ofstream ofs(filename);
        // save data to archive
        boost::archive::binary_oarchive oa(ofs);
        // write class instance to archive
        oa << TP;
    }
    //~~~~~~~~~~~~~~~~~~~For Multi_Pack save ~~~~~~~~~~~~~~~~~~~~~~~~~//
    void save(Multi_Pack &P, std::string filename)
    {
        std::ofstream ofs(filename);
        // save data to archive
        boost::archive::binary_oarchive oa(ofs);
        // write class instance to archive
        oa << P;
    }
    void load(SingleP &SP, std::string filename)
    {
        std::ifstream ifs(filename);
        // save data to archive
        boost::archive::binary_iarchive ia(ifs);
        // write class instance to archive
        ia >> SP;
    }
    //
    //
    void load(DoubleP &DP, std::string filename)
    {
        std::ifstream ifs(filename);
        // save data to archive
        boost::archive::binary_iarchive ia(ifs);
        // write class instance to archive
        ia >> DP;
    }
    void load(TripleP &TP, std::string filename)
    {
        std::ifstream ifs(filename);
        // save data to archive
        boost::archive::binary_iarchive ia(ifs);
        // write class instance to archive
        ia >> TP;
    }
    //~~~~~~~~~~~~~~~~~~~For Multi_Pack load ~~~~~~~~~~~~~~~~~~~~~~~~~//
    void load(Multi_Pack &P, std::string filename)
    {
        std::ifstream ifs(filename);
        // save data to archive
        boost::archive::binary_iarchive ia(ifs);
        // write class instance to archive
        ia >> P;
    }
};

} // end namespace ghf

#endif // GHF_SERIAL_MULTI_CONTROL_H
