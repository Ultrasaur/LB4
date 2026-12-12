#include "CarBeacon.h"
#include "Filter.h"

#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <locale>
#include <sstream>
#include <string>
#include <vector>
#include <algorithm>

struct Point { double x, y; };
typedef std::vector<Point> Trajectory;

static bool parseNumber(const std::string& text, double& value)
{
    std::string normalized = text;
    std::replace(normalized.begin(), normalized.end(), ',', '.');
    std::istringstream stream(normalized);
    stream.imbue(std::locale::classic());
    if (!(stream >> value)) return false;
    stream >> std::ws;
    return stream.eof() && std::isfinite(value) && value > 0.0;
}

static bool readCSV(const std::string& filename,
                    std::vector<std::array<double, 3> >& readings)
{
    std::ifstream file(filename.c_str());
    if (!file.is_open())
    {
        std::cerr << "Cannot open " << filename << '\n';
        return false;
    }

    std::string line;
    int lineNumber = 0;
    while (std::getline(file, line))
    {
        ++lineNumber;
        if (line.empty()) continue;

        std::stringstream rowStream(line);
        std::string field;
        std::array<double, 3> row;
        for (int column = 0; column < 3; ++column)
        {
            if (!std::getline(rowStream, field, ';') ||
                !parseNumber(field, row[column]))
            {
                std::cerr << "Invalid value in " << filename
                          << ", line " << lineNumber << '\n';
                return false;
            }
        }
        if (std::getline(rowStream, field, ';'))
        {
            std::cerr << "Too many columns in " << filename
                      << ", line " << lineNumber << '\n';
            return false;
        }
        readings.push_back(row);
    }
    return !readings.empty();
}

static std::vector<double> getColumn(
    const std::vector<std::array<double, 3> >& readings, int column)
{
    std::vector<double> result;
    for (std::size_t i = 0; i < readings.size(); ++i)
        result.push_back(readings[i][column]);
    return result;
}

static bool calculateTrajectory(const std::vector<std::array<double, 3> >& readings,
                                Trajectory& trajectory,
                                const std::string& seriesName,
                                int& fallbackCount)
{
    Car car;
    car.setBeacon(0, Beacon("Lirien", 1.0, 2.0, 0.0));
    car.setBeacon(1, Beacon("Tairion", 15.0, 30.0, 0.0));
    car.setBeacon(2, Beacon("Silmarion", 45.0, 15.0, 0.0));

    for (std::size_t i = 0; i < readings.size(); ++i)
    {
        for (int station = 0; station < 3; ++station)
        {
            if (!car.setDistance(station, readings[i][station]))
                return false;
        }

        if (!car.calculateCoordinates())
        {
            std::cerr << "Central-curve calculation failed for " << seriesName
                      << " at step " << (i + 1) << '\n';
            return false;
        }
        trajectory.push_back(Point{car.getX(), car.getY()});
    }
    fallbackCount = car.getFallbackCount();
    return true;
}


static Trajectory filterCoordinateTrajectory(const Trajectory& input,
                                             double alpha,
                                             bool thirdOrder)
{
    std::vector<double> x, y;
    x.reserve(input.size());
    y.reserve(input.size());
    for (std::size_t i = 0; i < input.size(); ++i)
    {
        x.push_back(input[i].x);
        y.push_back(input[i].y);
    }

    const std::vector<double> filteredX = thirdOrder
        ? thirdOrderExponentialMovingAverage(x, alpha)
        : exponentialMovingAverage(x, alpha);
    const std::vector<double> filteredY = thirdOrder
        ? thirdOrderExponentialMovingAverage(y, alpha)
        : exponentialMovingAverage(y, alpha);

    Trajectory result;
    result.reserve(input.size());
    for (std::size_t i = 0; i < input.size(); ++i)
        result.push_back(Point{filteredX[i], filteredY[i]});
    return result;
}

static bool saveTrajectory(const std::string& filename,
                           const Trajectory& raw,
                           const Trajectory& ema,
                           const Trajectory& ema3)
{
    std::ofstream out(filename.c_str());
    if (!out.is_open()) return false;
    out << "step;raw_x;raw_y;ema_x;ema_y;ema3_x;ema3_y\n";
    out << std::setprecision(12);
    for (std::size_t i = 0; i < raw.size(); ++i)
        out << i + 1 << ';' << raw[i].x << ';' << raw[i].y << ';'
            << ema[i].x << ';' << ema[i].y << ';'
            << ema3[i].x << ';' << ema3[i].y << '\n';
    return true;
}

static void writeSvg(const std::string& filename,
                     const std::array<Trajectory, 3>& trajectories,
                     const std::array<Trajectory, 3>& raw,
                     const std::array<Trajectory, 3>& ema,
                     const std::array<Trajectory, 3>& ema3,
                     const std::string& title)
{
    const double bx[3] = {1.0, 15.0, 45.0};
    const double by[3] = {2.0, 30.0, 15.0};
    double minX = 0.0, maxX = 50.0, minY = 0.0, maxY = 35.0;
    // Identical axes on all three plots make the filtering variants comparable.
    const std::array<const Trajectory*, 9> all = {{
        &raw[0], &ema[0], &ema3[0], &raw[1], &ema[1], &ema3[1],
        &raw[2], &ema[2], &ema3[2]
    }};
    for (std::size_t k = 0; k < all.size(); ++k)
        for (std::size_t i = 0; i < all[k]->size(); ++i)
        {
            minX = std::min(minX, all[k]->at(i).x); maxX = std::max(maxX, all[k]->at(i).x);
            minY = std::min(minY, all[k]->at(i).y); maxY = std::max(maxY, all[k]->at(i).y);
        }
    double padX = std::max(2.0, (maxX - minX) * 0.05);
    double padY = std::max(2.0, (maxY - minY) * 0.05);
    minX -= padX; maxX += padX; minY -= padY; maxY += padY;
    const int W = 1100, H = 820;
    const double left = 90, top = 55, plotW = 930, plotH = 650;
    const double sx = plotW / (maxX - minX), sy = plotH / (maxY - minY);
    const char* colors[3] = {"#1f77b4", "#d62728", "#2ca02c"};
    const char* names[3] = {"Автомобиль 1 (D41)", "Автомобиль 2 (D42)", "Автомобиль 3 (D43)"};
    std::ofstream out(filename.c_str());
    if (!out.is_open()) { std::cerr << "Cannot write " << filename << '\n'; return; }
    out << "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"" << W
        << "\" height=\"" << H << "\" viewBox=\"0 0 " << W << ' ' << H << "\">\n";
    out << "<rect width=\"100%\" height=\"100%\" fill=\"white\"/>\n";
    out << "<text x=\"550\" y=\"28\" text-anchor=\"middle\" font-size=\"20\">" << title << "</text>\n";
    double xStep=(maxX-minX)/10.0, yStep=(maxY-minY)/8.0;
    for(int gx=0;gx<=10;++gx){ double v=minX+gx*xStep, x=left+(v-minX)*sx;
        out << "<line x1=\""<<x<<"\" y1=\""<<top<<"\" x2=\""<<x<<"\" y2=\""<<top+plotH<<"\" stroke=\"#dddddd\"/><text x=\""<<x<<"\" y=\""<<top+plotH+22<<"\" text-anchor=\"middle\" font-size=\"12\">"<<std::setprecision(4)<<v<<"</text>\n"; }
    for(int gy=0;gy<=8;++gy){ double v=minY+gy*yStep, y=top+plotH-(v-minY)*sy;
        out << "<line x1=\""<<left<<"\" y1=\""<<y<<"\" x2=\""<<left+plotW<<"\" y2=\""<<y<<"\" stroke=\"#dddddd\"/><text x=\"75\" y=\""<<y+4<<"\" text-anchor=\"end\" font-size=\"12\">"<<std::setprecision(4)<<v<<"</text>\n"; }
    out << "<rect x=\""<<left<<"\" y=\""<<top<<"\" width=\""<<plotW<<"\" height=\""<<plotH<<"\" fill=\"none\" stroke=\"black\"/>\n";
    out << "<text x=\"555\" y=\"755\" text-anchor=\"middle\" font-size=\"16\">X</text><text x=\"22\" y=\"380\" transform=\"rotate(-90 22 380)\" text-anchor=\"middle\" font-size=\"16\">Y</text>\n";
    for(int c=0;c<3;++c){ out << "<polyline fill=\"none\" stroke=\""<<colors[c]<<"\" stroke-width=\"2\" points=\"";
        for(std::size_t i=0;i<trajectories[c].size();++i){ double px=left+(trajectories[c][i].x-minX)*sx, py=top+plotH-(trajectories[c][i].y-minY)*sy; out<<px<<','<<py<<' '; }
        out << "\"/>\n"; }
    const char* beaconNames[3]={"Лириэн","Тэйрион","Сильмарион"};
    for(int i=0;i<3;++i){ double px=left+(bx[i]-minX)*sx, py=top+plotH-(by[i]-minY)*sy;
        out << "<circle cx=\""<<px<<"\" cy=\""<<py<<"\" r=\"7\" fill=\"#ff9900\" stroke=\"black\"/><text x=\""<<px+9<<"\" y=\""<<py-9<<"\" font-size=\"13\">"<<beaconNames[i]<<"</text>\n"; }
    for(int c=0;c<3;++c){ int x=80+c*340; out << "<line x1=\""<<x<<"\" y1=\"785\" x2=\""<<x+28<<"\" y2=\"785\" stroke=\""<<colors[c]<<"\" stroke-width=\"4\"/><text x=\""<<x+35<<"\" y=\"789\" font-size=\"12\">"<<names[c]<<"</text>\n"; }
    out << "</svg>\n";
}

int main()
{
    const std::string filenames[3] = {"D41.csv", "D42.csv", "D43.csv"};
    const double alpha = 0.05;
    std::array<Trajectory, 3> raw, ema, ema3;

    for (int car = 0; car < 3; ++car)
    {
        std::vector<std::array<double, 3> > readings;
        if (!readCSV(filenames[car], readings))
        {
            std::cerr << "Input error: " << filenames[car] << '\n';
            return 1;
        }

        const std::string carName = "D4" + std::to_string(car + 1);
        int fallbackCount = 0;

        // Solve each original distance triple exactly once. The resulting
        // coordinate sequence is the input to both EMA variants.
        if (!calculateTrajectory(readings, raw[car], carName, fallbackCount))
            return 1;

        ema[car] = filterCoordinateTrajectory(raw[car], alpha, false);
        ema3[car] = filterCoordinateTrajectory(raw[car], alpha, true);

        std::string output = "trajectory_D4" + std::to_string(car + 1) + ".csv";
        if (!saveTrajectory(output, raw[car], ema[car], ema3[car]))
        {
            std::cerr << "Cannot write " << output << '\n';
            return 1;
        }
        std::cout << filenames[car] << ": " << readings.size()
                  << " measurements processed -> " << output << '\n';
        std::cout << "Seven-region fallback count: "
                  << fallbackCount << " / " << readings.size() << '\n';
    }

    writeSvg("trajectories_no_filter.svg", raw, raw, ema, ema3, "Траектории без фильтрации");
    writeSvg("trajectories_ema1.svg", ema, raw, ema, ema3, "Траектории после фильтрации EMA-1");
    writeSvg("trajectories_ema3.svg", ema3, raw, ema, ema3, "Траектории после фильтрации EMA-3");
    std::cout << "Three trajectory graphs saved (no filter, EMA-1, EMA-3)\n";
    std::cout << "EMA alpha = " << alpha << '\n';
    return 0;
}
