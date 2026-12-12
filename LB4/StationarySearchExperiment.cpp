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

static int regionMask(const StationaryPoint2D& p,const double bx[3],
                      const double by[3],const double d[3])
{
    int mask=0;
    for(int i=0;i<3;++i){
        const double dx=p.x-bx[i],dy=p.y-by[i];
        if(dx*dx+dy*dy<d[i]*d[i])mask|=(1<<i);
    }
    return mask;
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

static bool sameRootSet(const std::vector<StationaryPoint2D>& a,
                        const std::vector<StationaryPoint2D>& b,double tolerance)
{
    if(a.size()!=b.size())return false;
    for(std::size_t i=0;i<a.size();++i)if(!containsRoot(b,a[i],tolerance))return false;
    for(std::size_t i=0;i<b.size();++i)if(!containsRoot(a,b[i],tolerance))return false;
    return true;
}

int main()
{
    const double bx[3]={1.0,15.0,45.0},by[3]={2.0,30.0,15.0};
    const char* files[3]={"D41.csv","D42.csv","D43.csv"};
    int total=0,unconstrainedMismatch=0,constrainedMismatch=0;
    int denseRoots=0,unconstrainedRoots=0,constrainedRoots=0;
    int nonEmptyRegions=0,unconvergedBoundary=0,convergedConstrained=0;
    int unconstrainedCrossings=0,unconstrainedConverged=0;
    int rootsByRegion[8]={0,0,0,0,0,0,0,0};
    int samplesWithMultipleRootsInRegion[8]={0,0,0,0,0,0,0,0};
    int rootsOutsideAllCircles=0;
    for(int f=0;f<3;++f){
        std::vector<std::array<double,3> > rows;
        if(!readMeasurements(files[f],rows)){std::cerr<<"Cannot read "<<files[f]<<"\\n";return 2;}
        int fileUnconstrainedMismatch=0,fileConstrainedMismatch=0;
        for(std::size_t n=0;n<rows.size();++n){
            const double d[3]={rows[n][0],rows[n][1],rows[n][2]};
            std::vector<StationaryPoint2D> dense,unconstrained,constrained;
            SevenRegionSearchStats us,cs;
            findStationaryPoints(bx,by,d,dense);
            findStationaryPointsSevenRegion(bx,by,d,unconstrained,us);
            findStationaryPointsSevenRegionConstrained(bx,by,d,constrained,cs);
            ++total;
            denseRoots+=static_cast<int>(dense.size());
            unconstrainedRoots+=static_cast<int>(unconstrained.size());
            constrainedRoots+=static_cast<int>(constrained.size());
            nonEmptyRegions+=cs.nonEmptyRegions;
            unconvergedBoundary+=cs.blockedAtRegionBoundary;
            convergedConstrained+=cs.convergedSeeds;
            unconstrainedCrossings+=us.convergedOutsideStartRegion;
            unconstrainedConverged+=us.convergedSeeds;
            const double tolerance=1e-3*(1.0+std::max(d[0],std::max(d[1],d[2])));
            if(!sameRootSet(dense,unconstrained,tolerance)){++unconstrainedMismatch;++fileUnconstrainedMismatch;}
            if(!sameRootSet(dense,constrained,tolerance)){++constrainedMismatch;++fileConstrainedMismatch;}
            int localCounts[8]={0,0,0,0,0,0,0,0};
            for(std::size_t i=0;i<dense.size();++i){
                const int mask=regionMask(dense[i],bx,by,d);
                ++rootsByRegion[mask];++localCounts[mask];
                if(mask==0)++rootsOutsideAllCircles;
            }
            for(int mask=0;mask<8;++mask)if(localCounts[mask]>1){
                ++samplesWithMultipleRootsInRegion[mask];
                if(samplesWithMultipleRootsInRegion[mask]==1){
                    std::cout<<"FIRST MULTI-ROOT REGION: "<<files[f]<<" sample "<<(n+1)
                             <<" mask="<<mask<<" distances="<<d[0]<<";"<<d[1]<<";"<<d[2]<<"\\n";
                    for(std::size_t q=0;q<dense.size();++q)
                        if(regionMask(dense[q],bx,by,d)==mask)
                            std::cout<<"  root x="<<dense[q].x<<" y="<<dense[q].y
                                     <<" F="<<dense[q].value<<" type="<<dense[q].classification
                                     <<" eigenvalues="<<dense[q].eigenvalue1<<";"<<dense[q].eigenvalue2<<"\\n";
                }
            }
        }
        std::cout<<files[f]<<": "<<rows.size()<<" samples; dense-vs-unconstrained mismatches="
                 <<fileUnconstrainedMismatch<<"; dense-vs-constrained mismatches="
                 <<fileConstrainedMismatch<<"\\n";
    }
    std::cout<<"TOTAL samples="<<total<<", dense roots="<<denseRoots
             <<", unconstrained seven-region roots="<<unconstrainedRoots
             <<", constrained seven-region roots="<<constrainedRoots<<"\\n";
    std::cout<<"Unconstrained: converged seeds="<<unconstrainedConverged
             <<", roots leaving start region="<<unconstrainedCrossings
             <<", mismatching samples="<<unconstrainedMismatch<<"\\n";
    std::cout<<"Constrained: non-empty regions="<<nonEmptyRegions
             <<", converged seeds="<<convergedConstrained
             <<", blocked by region boundary="<<unconvergedBoundary
             <<", mismatching samples="<<constrainedMismatch<<"\\n";
    std::cout<<"Dense roots by region mask (0 means outside all three circles):\\n";
    for(int mask=0;mask<8;++mask)
        std::cout<<"  mask "<<mask<<": roots="<<rootsByRegion[mask]
                 <<", samples with multiple roots in region="<<samplesWithMultipleRootsInRegion[mask]<<"\\n";
    std::cout<<"Dense roots outside all circles="<<rootsOutsideAllCircles<<"\\n";
    return 0;
}
