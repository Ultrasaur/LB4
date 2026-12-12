#include "StationaryPoints.h"

#include <algorithm>
#include <cmath>
#include <limits>

namespace
{
struct Vec2 { double x, y; };
struct Evaluation { double value; Vec2 gradient; double h00, h01, h11; };

double norm(Vec2 v) { return std::sqrt(v.x * v.x + v.y * v.y); }

bool evaluate(Vec2 p, const double bx[3], const double by[3],
              const double d[3], Evaluation& e)
{
    e.value = 0.0;
    e.gradient = Vec2{0.0, 0.0};
    e.h00 = e.h01 = e.h11 = 0.0;
    for (int i = 0; i < 3; ++i)
    {
        const double vx = p.x - bx[i], vy = p.y - by[i];
        const double r2 = vx * vx + vy * vy;
        if (r2 < 1e-20) return false;
        const double r = std::sqrt(r2);
        const double residual = r - d[i];
        e.value += 0.5 * residual * residual;
        e.gradient.x += residual * vx / r;
        e.gradient.y += residual * vy / r;
        const double c = 1.0 - d[i] / r;
        const double k = d[i] / (r2 * r);
        e.h00 += c + k * vx * vx;
        e.h01 += k * vx * vy;
        e.h11 += c + k * vy * vy;
    }
    return std::isfinite(e.value) && std::isfinite(e.gradient.x) &&
           std::isfinite(e.gradient.y) && std::isfinite(e.h00) &&
           std::isfinite(e.h01) && std::isfinite(e.h11);
}

bool solveLinear2x2(double a, double b, double c, Vec2 rhs, Vec2& step)
{
    const double det = a * c - b * b;
    const double scale = std::max(1.0, std::max(std::fabs(a * c), b * b));
    if (!std::isfinite(det) || std::fabs(det) <= 1e-14 * scale)
        return false;
    step = Vec2{(rhs.x * c - b * rhs.y) / det,
                (a * rhs.y - b * rhs.x) / det};
    return std::isfinite(step.x) && std::isfinite(step.y);
}

// Newton root solver for grad(F)=0. The primary step solves H*p=-grad(F)
// directly. A backtracking line search minimizes the root merit function
// 0.5*||grad(F)||^2 (not F), which allows convergence to saddles as well
// as minima. If the Hessian is singular or its Newton direction is not a
// descent direction for that merit function, a regularized normal-equation
// step is used as a safeguarded fallback.
bool solveFromSeed(Vec2 seed, const double bx[3], const double by[3],
                   const double d[3], double scale, Vec2& answer)
{
    Vec2 p = seed;
    Evaluation e;
    if (!evaluate(p, bx, by, d, e)) return false;
    const double tolerance = 1e-8 * (1.0 + scale);

    for (int iteration = 0; iteration < 250; ++iteration)
    {
        const double gnorm = norm(e.gradient);
        if (gnorm <= tolerance) { answer = p; return true; }

        Vec2 step{0.0, 0.0};
        bool haveStep = solveLinear2x2(e.h00, e.h01, e.h11,
                                      Vec2{-e.gradient.x, -e.gradient.y}, step);

        // A Newton direction must decrease ||grad(F)|| locally for the
        // chosen merit function. Otherwise use a Levenberg-regularized
        // least-squares correction to obtain a safe root-finding direction.
        const double directional = haveStep ?
            e.gradient.x * (e.h00 * step.x + e.h01 * step.y) +
            e.gradient.y * (e.h01 * step.x + e.h11 * step.y) : 0.0;
        if (!haveStep || !std::isfinite(directional) || directional >= -1e-14 * gnorm * gnorm)
        {
            haveStep = false;
            double lambda = 1e-10;
            for (int attempt = 0; attempt < 14 && !haveStep; ++attempt)
            {
                const double a = e.h00 * e.h00 + e.h01 * e.h01 + lambda;
                const double b = e.h01 * (e.h00 + e.h11);
                const double c = e.h01 * e.h01 + e.h11 * e.h11 + lambda;
                const Vec2 rhs{
                    -(e.h00 * e.gradient.x + e.h01 * e.gradient.y),
                    -(e.h01 * e.gradient.x + e.h11 * e.gradient.y)};
                haveStep = solveLinear2x2(a, b, c, rhs, step);
                if (haveStep)
                {
                    const double descent =
                        e.gradient.x * (e.h00 * step.x + e.h01 * step.y) +
                        e.gradient.y * (e.h01 * step.x + e.h11 * step.y);
                    if (!std::isfinite(descent) || descent >= 0.0) haveStep = false;
                }
                lambda *= 10.0;
            }
        }
        if (!haveStep) return false;

        bool accepted = false;
        for (int backtrack = 0; backtrack < 24; ++backtrack)
        {
            const double factor = std::ldexp(1.0, -backtrack);
            const Vec2 candidate{p.x + factor * step.x, p.y + factor * step.y};
            Evaluation next;
            if (evaluate(candidate, bx, by, d, next) &&
                norm(next.gradient) < gnorm)
            {
                p = candidate;
                e = next;
                accepted = true;
                break;
            }
        }
        if (!accepted) return false;
    }

    if (evaluate(p, bx, by, d, e) && norm(e.gradient) <= 10.0 * tolerance)
    {
        answer = p;
        return true;
    }
    return false;
}

bool addUnique(std::vector<StationaryPoint2D>& points, Vec2 p,
               const double bx[3], const double by[3], const double d[3],
               double scale)
{
    for (std::size_t i = 0; i < points.size(); ++i)
        if (std::hypot(points[i].x - p.x, points[i].y - p.y) < 1e-4 * (1.0 + scale))
            return false;

    Evaluation e;
    if (!evaluate(p, bx, by, d, e)) return false;
    const double trace = e.h00 + e.h11;
    const double disc = std::sqrt(std::max(0.0,
        (e.h00 - e.h11) * (e.h00 - e.h11) + 4.0 * e.h01 * e.h01));
    const double l1 = 0.5 * (trace - disc);
    const double l2 = 0.5 * (trace + disc);
    const double threshold = 1e-7 * std::max(1.0, std::max(std::fabs(l1), std::fabs(l2)));
    int type = 0;
    if (l1 > threshold) type = 1;
    else if (l2 < -threshold) type = -1;
    points.push_back(StationaryPoint2D{p.x, p.y, 2.0 * e.value, l1, l2, type});
    return true;
}

bool descend(Vec2 start, const double bx[3], const double by[3],
             const double d[3], double scale, std::vector<Vec2>& path,
             Vec2& endpoint)
{
    Vec2 p = start;
    Evaluation e;
    if (!evaluate(p, bx, by, d, e)) return false;
    path.clear();
    path.push_back(p);
    const double tolerance = 2e-7 * (1.0 + scale);

    for (int iteration = 0; iteration < 6000; ++iteration)
    {
        const double gnorm = norm(e.gradient);
        if (gnorm < tolerance && iteration > 8)
        {
            endpoint = p;
            return true;
        }

        double step = std::min(1.0, 0.5 * scale / std::max(gnorm, 1e-12));
        bool accepted = false;
        for (int backtrack = 0; backtrack < 30; ++backtrack)
        {
            Vec2 candidate = Vec2{p.x - step * e.gradient.x,
                                  p.y - step * e.gradient.y};
            Evaluation next;
            if (evaluate(candidate, bx, by, d, next) &&
                next.value < e.value - 1e-14 * std::max(1.0, e.value))
            {
                p = candidate;
                e = next;
                accepted = true;
                if (path.size() < 10000) path.push_back(p);
                break;
            }
            step *= 0.5;
        }
        if (!accepted) break;
    }
    if (norm(e.gradient) < 5.0 * tolerance)
    {
        endpoint = p;
        return true;
    }
    return false;
}

double segmentDistanceSquared(Vec2 p, Vec2 a, Vec2 b, Vec2& projection)
{
    const double dx = b.x - a.x, dy = b.y - a.y;
    const double length2 = dx * dx + dy * dy;
    double t = length2 > 1e-24 ?
        ((p.x - a.x) * dx + (p.y - a.y) * dy) / length2 : 0.0;
    t = std::max(0.0, std::min(1.0, t));
    projection = Vec2{a.x + t * dx, a.y + t * dy};
    const double ex = p.x - projection.x, ey = p.y - projection.y;
    return ex * ex + ey * ey;
}
}

bool findStationaryPoints(const double bx[3], const double by[3],
                          const double d[3], std::vector<StationaryPoint2D>& points)
{
    const std::vector<StationaryPoint2D> empty;
    return findStationaryPoints(bx, by, d, points, empty);
}

bool findStationaryPoints(const double bx[3], const double by[3],
                          const double d[3], std::vector<StationaryPoint2D>& points,
                          const std::vector<StationaryPoint2D>& previous)
{
    points.clear();
    double maxDistance = 0.0;
    double minX = bx[0], maxX = bx[0], minY = by[0], maxY = by[0];
    for (int i = 0; i < 3; ++i)
    {
        if (!std::isfinite(bx[i]) || !std::isfinite(by[i]) ||
            !std::isfinite(d[i]) || d[i] <= 0.0) return false;
        maxDistance = std::max(maxDistance, d[i]);
        minX = std::min(minX, bx[i]); maxX = std::max(maxX, bx[i]);
        minY = std::min(minY, by[i]); maxY = std::max(maxY, by[i]);
    }
    const double scale = std::max(1.0, maxDistance);
    minX -= maxDistance; maxX += maxDistance;
    minY -= maxDistance; maxY += maxDistance;

    // Adaptive multistart search. The initial 17x17 lattice preserves
    // global coverage. We then probe every cell centre; cells whose probes
    // converge to different roots or mix convergence/failure are subdivided
    // once more. This concentrates extra LM starts near apparent basin
    // boundaries without imposing the (invalid) one-root-per-circle-region
    // assumption.
    const int divisions = 16;
    const int side = divisions + 1;
    std::vector<int> nodeRoots(side * side, -1);
    const auto runSeed = [&](double x, double y) -> int
    {
        Vec2 stationary;
        if (!solveFromSeed(Vec2{x, y}, bx, by, d, scale, stationary))
            return -1;
        addUnique(points, stationary, bx, by, d, scale);
        int nearest = -1;
        double best = std::numeric_limits<double>::infinity();
        for (std::size_t k = 0; k < points.size(); ++k)
        {
            const double distance = std::hypot(points[k].x - stationary.x,
                                               points[k].y - stationary.y);
            if (distance < best) { best = distance; nearest = static_cast<int>(k); }
        }
        return nearest;
    };

    for (int iy = 0; iy <= divisions; ++iy)
        for (int ix = 0; ix <= divisions; ++ix)
        {
            const double x = minX + (maxX - minX) * ix / divisions;
            const double y = minY + (maxY - minY) * iy / divisions;
            nodeRoots[iy * side + ix] = runSeed(x, y);
        }

    for (int iy = 0; iy < divisions; ++iy)
        for (int ix = 0; ix < divisions; ++ix)
        {
            const double x0 = minX + (maxX - minX) * ix / divisions;
            const double x1 = minX + (maxX - minX) * (ix + 1) / divisions;
            const double y0 = minY + (maxY - minY) * iy / divisions;
            const double y1 = minY + (maxY - minY) * (iy + 1) / divisions;
            const int roots[4] = {
                nodeRoots[iy * side + ix],
                nodeRoots[iy * side + ix + 1],
                nodeRoots[(iy + 1) * side + ix],
                nodeRoots[(iy + 1) * side + ix + 1]
            };
            const int centreRoot = runSeed(0.5 * (x0 + x1), 0.5 * (y0 + y1));
            bool haveSuccess = centreRoot >= 0, haveFailure = centreRoot < 0;
            int firstRoot = centreRoot;
            bool mixedRoots = false;
            for (int k = 0; k < 4; ++k)
            {
                if (roots[k] < 0) haveFailure = true;
                else
                {
                    haveSuccess = true;
                    if (firstRoot < 0) firstRoot = roots[k];
                    else if (roots[k] != firstRoot) mixedRoots = true;
                }
            }
            if (mixedRoots || (haveSuccess && haveFailure))
            {
                // Four child-cell centres form the second, locally refined level.
                const double xm = 0.5 * (x0 + x1), ym = 0.5 * (y0 + y1);
                runSeed(0.5 * (x0 + xm), 0.5 * (y0 + ym));
                runSeed(0.5 * (xm + x1), 0.5 * (y0 + ym));
                runSeed(0.5 * (x0 + xm), 0.5 * (ym + y1));
                runSeed(0.5 * (xm + x1), 0.5 * (ym + y1));
            }
        }

    if (!previous.empty())
    {
        const double offset = 0.02 * (1.0 + scale);
        for (std::size_t i = 0; i < previous.size(); ++i)
        {
            const Vec2 root = Vec2{previous[i].x, previous[i].y};
            const Vec2 seeds[5] = {
                root, Vec2{root.x + offset, root.y},
                Vec2{root.x - offset, root.y},
                Vec2{root.x, root.y + offset},
                Vec2{root.x, root.y - offset}
            };
            for (int k = 0; k < 5; ++k)
            {
                Vec2 stationary;
                if (solveFromSeed(seeds[k], bx, by, d, scale, stationary))
                    addUnique(points, stationary, bx, by, d, scale);
            }
        }
    }

    std::sort(points.begin(), points.end(),
        [](const StationaryPoint2D& a, const StationaryPoint2D& b) {
            if (a.value != b.value) return a.value < b.value;
            if (a.x != b.x) return a.x < b.x;
            return a.y < b.y;
        });
    return !points.empty();
}


struct RegionCircle { double x, y, r; };
struct RegionSeed { double x, y; int mask; };

int circleRegionMask(double x, double y, const RegionCircle circles[3])
{
    int mask = 0;
    for (int i = 0; i < 3; ++i) {
        const double dx = x - circles[i].x, dy = y - circles[i].y;
        if (dx * dx + dy * dy < circles[i].r * circles[i].r) mask |= (1 << i);
    }
    return mask;
}

void addRegionCircleIntersections(const RegionCircle& a, const RegionCircle& b,
                                  std::vector<double>& angles)
{
    const double dx=b.x-a.x, dy=b.y-a.y, distance=std::hypot(dx,dy);
    if (distance < 1e-12 || distance > a.r+b.r ||
        distance < std::fabs(a.r-b.r)) return;
    const double along=(a.r*a.r-b.r*b.r+distance*distance)/(2.0*distance);
    double h2=a.r*a.r-along*along;
    if (h2 < -1e-9) return;
    h2=std::max(0.0,h2);
    const double h=std::sqrt(h2);
    const double baseX=a.x+along*dx/distance, baseY=a.y+along*dy/distance;
    const double offX=-dy*h/distance, offY=dx*h/distance;
    angles.push_back(std::atan2(baseY+offY-a.y,baseX+offX-a.x));
    if (h>1e-10) angles.push_back(std::atan2(baseY-offY-a.y,baseX-offX-a.x));
}

// Uses the same geometric construction as the existing seven-region fallback:
// a representative point is chosen well inside each non-empty bounded
// circle-arrangement region. The unbounded mask 0 is deliberately excluded.
std::vector<RegionSeed> buildSevenRegionSeeds(const double bx[3], const double by[3],
                                              const double d[3])
{
    const double pi=3.14159265358979323846;
    RegionCircle circles[3];
    double scale=1.0;
    for(int i=0;i<3;++i){circles[i]=RegionCircle{bx[i],by[i],d[i]};scale=std::max(scale,d[i]);}
    RegionSeed best[8];
    double bestMargin[8];
    bool have[8]={false,false,false,false,false,false,false,false};
    for(int i=0;i<8;++i)bestMargin[i]=-1.0;
    const double offsets[]={1e-5,1e-4,1e-3,1e-2,0.05,0.1,0.2,0.35};
    for(int c=0;c<3;++c){
        std::vector<double> angles;
        for(int other=0;other<3;++other)if(other!=c)
            addRegionCircleIntersections(circles[c],circles[other],angles);
        if(angles.size()<2)continue;
        std::sort(angles.begin(),angles.end());
        for(std::size_t k=0;k<angles.size();++k){
            double a0=angles[k],a1=angles[(k+1)%angles.size()];
            if(k+1==angles.size())a1+=2.0*pi;
            const double angle=0.5*(a0+a1),ux=std::cos(angle),uy=std::sin(angle);
            for(int side=-1;side<=1;side+=2)for(std::size_t q=0;q<sizeof(offsets)/sizeof(offsets[0]);++q){
                const double radius=circles[c].r+side*offsets[q]*scale;
                if(radius<=0.0)continue;
                const double x=circles[c].x+radius*ux,y=circles[c].y+radius*uy;
                const int mask=circleRegionMask(x,y,circles);
                if(mask==0)continue;
                double margin=std::numeric_limits<double>::infinity();
                for(int j=0;j<3;++j)margin=std::min(margin,std::fabs(std::hypot(x-circles[j].x,y-circles[j].y)-circles[j].r));
                if(margin>bestMargin[mask]){bestMargin[mask]=margin;best[mask]=RegionSeed{x,y,mask};have[mask]=true;}
            }
        }
    }
    std::vector<RegionSeed> result;
    for(int mask=1;mask<8;++mask)if(have[mask])result.push_back(best[mask]);
    return result;
}


bool segmentStaysInRegion(Vec2 from, Vec2 to, const RegionCircle circles[3], int mask)
{
    const Vec2 step=Vec2{to.x-from.x,to.y-from.y};
    const double step2=step.x*step.x+step.y*step.y;
    for(int i=0;i<3;++i){
        const Vec2 q=Vec2{from.x-circles[i].x,from.y-circles[i].y};
        const double radius2=circles[i].r*circles[i].r;
        if(mask&(1<<i)){
            const Vec2 end=Vec2{to.x-circles[i].x,to.y-circles[i].y};
            if(end.x*end.x+end.y*end.y>=radius2)return false;
        }else{
            double t=0.0;
            if(step2>1e-24)t=std::max(0.0,std::min(1.0,-(q.x*step.x+q.y*step.y)/step2));
            const double cx=q.x+t*step.x,cy=q.y+t*step.y;
            if(cx*cx+cy*cy<=radius2)return false;
        }
    }
    return true;
}

bool solveFromSeedWithinRegion(Vec2 seed, const double bx[3], const double by[3],
                               const double d[3], double scale, int regionMask,
                               Vec2& answer, bool& boundaryBlocked)
{
    const RegionCircle circles[3]={
        RegionCircle{bx[0],by[0],d[0]},RegionCircle{bx[1],by[1],d[1]},
        RegionCircle{bx[2],by[2],d[2]}
    };
    boundaryBlocked=false;
    if(circleRegionMask(seed.x,seed.y,circles)!=regionMask)return false;
    Vec2 p=seed;
    Evaluation e;
    if(!evaluate(p,bx,by,d,e))return false;
    const double tolerance=1e-8*(1.0+scale);
    for(int iteration=0;iteration<250;++iteration){
        const double gnorm=norm(e.gradient);
        if(gnorm<=tolerance){answer=p;return true;}
        Vec2 step{0.0,0.0};
        bool haveStep=solveLinear2x2(e.h00,e.h01,e.h11,
                                    Vec2{-e.gradient.x,-e.gradient.y},step);
        const double directional=haveStep?
            e.gradient.x*(e.h00*step.x+e.h01*step.y)+
            e.gradient.y*(e.h01*step.x+e.h11*step.y):0.0;
        if(!haveStep||!std::isfinite(directional)||
           directional>=-1e-14*gnorm*gnorm){
            haveStep=false;
            double lambda=1e-10;
            for(int attempt=0;attempt<14&&!haveStep;++attempt){
                const double a=e.h00*e.h00+e.h01*e.h01+lambda;
                const double b=e.h01*(e.h00+e.h11);
                const double c=e.h01*e.h01+e.h11*e.h11+lambda;
                const Vec2 rhs{-(e.h00*e.gradient.x+e.h01*e.gradient.y),
                               -(e.h01*e.gradient.x+e.h11*e.gradient.y)};
                haveStep=solveLinear2x2(a,b,c,rhs,step);
                if(haveStep){
                    const double descent=
                        e.gradient.x*(e.h00*step.x+e.h01*step.y)+
                        e.gradient.y*(e.h01*step.x+e.h11*step.y);
                    if(!std::isfinite(descent)||descent>=0.0)haveStep=false;
                }
                lambda*=10.0;
            }
        }
        if(!haveStep)return false;
        bool accepted=false;
        for(int backtrack=0;backtrack<24;++backtrack){
            const double factor=std::ldexp(1.0,-backtrack);
            const Vec2 candidate{p.x+factor*step.x,p.y+factor*step.y};
            if(!segmentStaysInRegion(p,candidate,circles,regionMask)){
                boundaryBlocked=true;continue;
            }
            Evaluation next;
            if(evaluate(candidate,bx,by,d,next)&&norm(next.gradient)<gnorm){
                p=candidate;e=next;accepted=true;break;
            }
        }
        if(!accepted)return false;
    }
    if(evaluate(p,bx,by,d,e)&&norm(e.gradient)<=10.0*tolerance){answer=p;return true;}
    return false;
}

static bool buildCentralCurvePoint(const double bx[3], const double by[3],
                                  const double d[3], CurvePoint2D& selected,
                                  std::vector<CurvePoint2D>* outputCurve,
                                  const std::vector<StationaryPoint2D>& points)
{
    std::vector<std::size_t> minima;
    for (std::size_t i = 0; i < points.size(); ++i)
        if (points[i].classification == 1) minima.push_back(i);

    if (minima.empty()) return false;

    // A single minimum is already the required representative point.
    // No saddle tracing or artificial midpoint is appropriate in this case.
    if (minima.size() == 1)
    {
        const StationaryPoint2D& minimum = points[minima[0]];
        selected = CurvePoint2D{minimum.x, minimum.y};
        if (outputCurve)
        {
            outputCurve->clear();
            outputCurve->push_back(selected);
        }
        return true;
    }

    const double scale = std::max(d[0], std::max(d[1], d[2]));
    const double offset = 1e-4 * (1.0 + scale);
    const double endpointTolerance = 1e-3 * (1.0 + scale);

    // Build every open curve traced from a saddle whose two descending
    // branches terminate at two different detected minima.
    std::vector<std::vector<Vec2> > curves;
    std::vector<double> curveErrors;
    std::vector<Vec2> curveSaddles;
    for (std::size_t s = 0; s < points.size(); ++s)
    {
        if (!(points[s].eigenvalue1 < 0.0 && points[s].eigenvalue2 > 0.0))
            continue;

        Evaluation e;
        const Vec2 saddle = Vec2{points[s].x, points[s].y};
        if (!evaluate(saddle, bx, by, d, e)) continue;

        const double lambda = points[s].eigenvalue1;
        Vec2 direction;
        if (std::fabs(e.h01) > 1e-12)
            direction = Vec2{e.h01, lambda - e.h00};
        else
            direction = (e.h00 <= e.h11) ? Vec2{1.0, 0.0} : Vec2{0.0, 1.0};

        const double directionNorm = norm(direction);
        if (directionNorm < 1e-15) continue;
        direction.x /= directionNorm;
        direction.y /= directionNorm;

        std::vector<Vec2> branchA, branchB;
        Vec2 endA, endB;
        if (!descend(Vec2{saddle.x + offset * direction.x,
                          saddle.y + offset * direction.y},
                     bx, by, d, scale, branchA, endA) ||
            !descend(Vec2{saddle.x - offset * direction.x,
                          saddle.y - offset * direction.y},
                     bx, by, d, scale, branchB, endB))
            continue;

        std::size_t minA = minima.size(), minB = minima.size();
        double distA = std::numeric_limits<double>::infinity();
        double distB = std::numeric_limits<double>::infinity();
        for (std::size_t k = 0; k < minima.size(); ++k)
        {
            const StationaryPoint2D& m = points[minima[k]];
            const double da = std::hypot(endA.x - m.x, endA.y - m.y);
            const double db = std::hypot(endB.x - m.x, endB.y - m.y);
            if (da < distA) { distA = da; minA = k; }
            if (db < distB) { distB = db; minB = k; }
        }

        if (minA == minima.size() || minB == minima.size() || minA == minB ||
            distA > endpointTolerance || distB > endpointTolerance)
            continue;

        std::vector<Vec2> curve;
        curve.reserve(branchA.size() + branchB.size() + 1);
        for (std::size_t i = branchA.size(); i > 0; --i)
            curve.push_back(branchA[i - 1]);
        curve.push_back(saddle);
        for (std::size_t i = 0; i < branchB.size(); ++i)
            curve.push_back(branchB[i]);

        if (curve.size() >= 3)
        {
            curves.push_back(curve);
            curveErrors.push_back(points[s].value);
            curveSaddles.push_back(saddle);
        }
    }

    if (curves.empty()) return false;

    // Select the connecting saddle with the smallest squared range error.
    // Its coordinate is the representative point for this measurement.
    std::size_t bestCurveIndex = 0;
    for (std::size_t c = 1; c < curves.size(); ++c)
        if (curveErrors[c] < curveErrors[bestCurveIndex])
            bestCurveIndex = c;

    selected = CurvePoint2D{curveSaddles[bestCurveIndex].x,
                            curveSaddles[bestCurveIndex].y};
    if (outputCurve)
    {
        outputCurve->clear();
        for (std::size_t i = 0; i < curves[bestCurveIndex].size(); ++i)
            outputCurve->push_back(CurvePoint2D{
                curves[bestCurveIndex][i].x, curves[bestCurveIndex][i].y});
    }
    return true;
}


bool findStationaryPointsSevenRegion(const double bx[3], const double by[3],
                                     const double d[3],
                                     std::vector<StationaryPoint2D>& points,
                                     SevenRegionSearchStats& stats)
{
    points.clear();
    stats=SevenRegionSearchStats{0,0,0,0};
    double maxDistance=0.0;
    for(int i=0;i<3;++i){
        if(!std::isfinite(bx[i])||!std::isfinite(by[i])||!std::isfinite(d[i])||d[i]<=0.0)return false;
        maxDistance=std::max(maxDistance,d[i]);
    }
    const double scale=std::max(1.0,maxDistance);
    const std::vector<RegionSeed> seeds=buildSevenRegionSeeds(bx,by,d);
    stats.nonEmptyRegions=static_cast<int>(seeds.size());
    for(std::size_t i=0;i<seeds.size();++i){
        Vec2 stationary;
        if(!solveFromSeed(Vec2{seeds[i].x,seeds[i].y},bx,by,d,scale,stationary))continue;
        ++stats.convergedSeeds;
        const RegionCircle circles[3] = {
            RegionCircle{bx[0],by[0],d[0]},
            RegionCircle{bx[1],by[1],d[1]},
            RegionCircle{bx[2],by[2],d[2]}
        };
        const int finalMask=circleRegionMask(stationary.x,stationary.y,circles);
        if(finalMask!=seeds[i].mask)++stats.convergedOutsideStartRegion;
        addUnique(points,stationary,bx,by,d,scale);
    }
    std::sort(points.begin(),points.end(),[](const StationaryPoint2D& a,const StationaryPoint2D& b){
        if(a.value!=b.value)return a.value<b.value;
        if(a.x!=b.x)return a.x<b.x;
        return a.y<b.y;
    });
    return !points.empty();
}


bool findStationaryPointsSevenRegionConstrained(
    const double bx[3], const double by[3], const double d[3],
    std::vector<StationaryPoint2D>& points, SevenRegionSearchStats& stats)
{
    points.clear();
    stats=SevenRegionSearchStats{0,0,0,0};
    double maxDistance=0.0;
    for(int i=0;i<3;++i){
        if(!std::isfinite(bx[i])||!std::isfinite(by[i])||!std::isfinite(d[i])||d[i]<=0.0)return false;
        maxDistance=std::max(maxDistance,d[i]);
    }
    const double scale=std::max(1.0,maxDistance);
    const std::vector<RegionSeed> seeds=buildSevenRegionSeeds(bx,by,d);
    stats.nonEmptyRegions=static_cast<int>(seeds.size());
    for(std::size_t i=0;i<seeds.size();++i){
        Vec2 stationary;bool blocked=false;
        if(!solveFromSeedWithinRegion(Vec2{seeds[i].x,seeds[i].y},bx,by,d,
                                      scale,seeds[i].mask,stationary,blocked)){
            if(blocked)++stats.blockedAtRegionBoundary;
            continue;
        }
        ++stats.convergedSeeds;
        addUnique(points,stationary,bx,by,d,scale);
    }
    std::sort(points.begin(),points.end(),[](const StationaryPoint2D& a,const StationaryPoint2D& b){
        if(a.value!=b.value)return a.value<b.value;
        if(a.x!=b.x)return a.x<b.x;
        return a.y<b.y;
    });
    return !points.empty();
}


bool findCentralCurvePoint(const double bx[3], const double by[3],
                           const double d[3], CurvePoint2D& selected,
                           std::vector<CurvePoint2D>* outputCurve)
{
    std::vector<StationaryPoint2D> points;
    if (!findStationaryPoints(bx, by, d, points)) return false;
    return buildCentralCurvePoint(bx, by, d, selected, outputCurve, points);
}

bool StationaryPointTracker::findCentralCurvePoint(
    const double bx[3], const double by[3], const double d[3],
    CurvePoint2D& selected, std::vector<CurvePoint2D>* curve)
{
    std::vector<StationaryPoint2D> current;
    const bool found = findStationaryPoints(bx, by, d, current, previous_);
    if (found)
    {
        previous_ = current;
        if (buildCentralCurvePoint(bx, by, d, selected, curve, current))
            return true;
    }

    // A coarse warm-start search can miss a root when the measurement geometry
    // changes. Retry with the full initial grid before reporting a failure.
    std::vector<StationaryPoint2D> fullSearch;
    if (!findStationaryPoints(bx, by, d, fullSearch))
        return false;
    previous_ = fullSearch;
    return buildCentralCurvePoint(bx, by, d, selected, curve, fullSearch);
}

void StationaryPointTracker::reset()
{
    previous_.clear();
}
