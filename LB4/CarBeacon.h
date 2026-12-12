#ifndef CAR_BEACON_H
#define CAR_BEACON_H

#include "StationaryPoints.h"

#include <array>
#include <string>

class Beacon
{
private:
    std::string name;
    std::array<double, 2> coordinate;
    double measuredDistance;
public:
    Beacon();
    Beacon(const std::string& beaconName, double x, double y, double distance);
    void setDistance(double distance);
    std::string getName() const;
    double getX() const;
    double getY() const;
    double getDistance() const;
};

class Car
{
private:
    std::array<Beacon, 3> beacons;
    bool beaconIsSet[3];
    double coordinateX;
    double coordinateY;
    int fallbackCount;
    StationaryPointTracker stationaryTracker;
public:
    Car();
    bool setBeacon(int index, const Beacon& beacon);
    bool setDistance(int index, double distance);
    bool calculateCoordinates();
    double getX() const;
    double getY() const;
    int getFallbackCount() const;
    void printMessage(const std::string& message) const;
};

#endif
