#include "StationaryPoints.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cctype>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

static bool readMeasurements(const std::string& path,
                             std::vector<std::array<double,3> >& rows)
{
    std::ifstream in(path.c_str());
    if(!in)return false;
    std::string line;
    while(std::getline(in,line)){
        if(line.empty())continue;
        std::replace(line.begin(),line.end(),',','.');
        std::stringstream ss(line);
        std::string field;
        std::array<double,3> row;
        for(int i=0;i<3;++i){
            if(!std::getline(ss,field,';'))return false;
            while(!field.empty()&&std::isspace(static_cast<unsigned char>(field.back())))field.pop_back();
            std::size_t first=0;while(first<field.size()&&std::isspace(static_cast<unsigned char>(field[first])))++first;
            field=field.substr(first);
            char* end=0; row[i]=std::strtod(field.c_str(),&end);
            if(end==field.c_str()||*end!='\0'||!std::isfinite(row[i]))return false;
        }
        if(std::getline(ss,field,';'))return false;
        rows.push_back(row);
    }
    return !rows.empty();
}

static bool containsRoot(const std::vector<StationaryPoint2D>& roots,
                         const StationaryPoint2D& candidate,double tolerance)
{
    for(std::size_t i=0;i<roots.size();++i)
        if(roots[i].classification==candidate.classification&&
           std::hypot(roots[i].x-candidate.x,roots[i].y-candidate.y)<tolerance)
            return true;
    return false;
}

int main()
{
    const double bx[3]={1.0,15.0,45.0},by[3]={2.0,30.0,15.0};
    const char* files[3]={"D41.csv","D42.csv","D43.csv"};
    int total=0, mismatchSamples=0, denseRoots=0, sevenRoots=0;
    int regions=0, converged=0, crossed=0, noSevenResult=0;
    for(int f=0;f<3;++f){
        std::vector<std::array<double,3> > rows;
        if(!readMeasurements(files[f],rows)){
            std::cerr<<"Cannot read "<<files[f]<<"\n";return 2;
        }
        int fileMismatch=0,fileCrossed=0,fileConverged=0;
        for(std::size_t n=0;n<rows.size();++n){
            const double d[3]={rows[n][0],rows[n][1],rows[n][2]};
            std::vector<StationaryPoint2D> reference,seven;
            SevenRegionSearchStats stats;
            findStationaryPoints(bx,by,d,reference);
            const bool gotSeven=findStationaryPointsSevenRegion(bx,by,d,seven,stats);
            ++total;
            regions+=stats.nonEmptyRegions;
            converged+=stats.convergedSeeds;
            crossed+=stats.convergedOutsideStartRegion;
            fileConverged+=stats.convergedSeeds;
            fileCrossed+=stats.convergedOutsideStartRegion;
            denseRoots+=static_cast<int>(reference.size());
            sevenRoots+=static_cast<int>(seven.size());
            if(!gotSeven)++noSevenResult;
            const double tolerance=1e-3*(1.0+std::max(d[0],std::max(d[1],d[2])));
            bool mismatch=(reference.size()!=seven.size());
            for(std::size_t i=0;i<reference.size();++i)
                if(!containsRoot(seven,reference[i],tolerance))mismatch=true;
            for(std::size_t i=0;i<seven.size();++i)
                if(!containsRoot(reference,seven[i],tolerance))mismatch=true;
            if(mismatch){
                ++mismatchSamples;++fileMismatch;
                if(fileMismatch<=12)
                    std::cout<<"  discrepancy "<<files[f]<<" sample "<<(n+1)
                             <<": dense="<<reference.size()<<", seven="<<seven.size()
                             <<", seeds="<<stats.nonEmptyRegions
                             <<", converged="<<stats.convergedSeeds
                             <<", crossed="<<stats.convergedOutsideStartRegion<<"\n";
            }
        }
        std::cout<<files[f]<<": "<<rows.size()<<" samples; mismatches="<<fileMismatch
                 <<"; converged seeds="<<fileConverged
                 <<"; roots leaving start region="<<fileCrossed<<"\n";
    }
    std::cout<<"TOTAL samples="<<total<<", dense roots="<<denseRoots
             <<", seven-region roots="<<sevenRoots
             <<", non-empty regions="<<regions
             <<", converged seeds="<<converged
             <<", region exits="<<crossed
             <<", samples without seven-region root="<<noSevenResult
             <<", mismatching samples="<<mismatchSamples<<"\n";
    return 0;
}
