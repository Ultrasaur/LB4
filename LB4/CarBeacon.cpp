#include "CarBeacon.h"
#include "StationaryPoints.h"
#include "CoordinateSearch.h"

#include <cmath>
#include <iostream>

Beacon::Beacon() : name(""), coordinate{{0.0, 0.0}}, measuredDistance(0.0) {}
Beacon::Beacon(const std::string& beaconName, double x, double y, double distance)
    : name(beaconName), coordinate{{x, y}}, measuredDistance(distance) {}
void Beacon::setDistance(double distance) { measuredDistance = distance; }
std::string Beacon::getName() const { return name; }
double Beacon::getX() const { return coordinate[0]; }
double Beacon::getY() const { return coordinate[1]; }
double Beacon::getDistance() const { return measuredDistance; }

Car::Car() : coordinateX(20.0), coordinateY(15.0), fallbackCount(0)
{
    for (int i = 0; i < 3; ++i) beaconIsSet[i] = false;
}

bool Car::setBeacon(int index, const Beacon& beacon)
{
    if (index < 0 || index >= 3) return false;
    beacons[index] = beacon;
    beaconIsSet[index] = true;
    return true;
}

bool Car::setDistance(int index, double distance)
{
    if (index < 0 || index >= 3 || !beaconIsSet[index] ||
        !std::isfinite(distance) || distance <= 0.0) return false;
    beacons[index].setDistance(distance);
    return true;
}

bool Car::calculateCoordinates()
{
    double bx[3], by[3], distances[3];
    for (int i = 0; i < 3; ++i)
    {
        if (!beaconIsSet[i]) return false;
        bx[i] = beacons[i].getX();
        by[i] = beacons[i].getY();
        distances[i] = beacons[i].getDistance();
        if (!std::isfinite(distances[i]) || distances[i] <= 0.0)
            return false;
    }
    CurvePoint2D central;
    if (stationaryTracker.findCentralCurvePoint(bx, by, distances, central))
    {
        coordinateX = central.x;
        coordinateY = central.y;
        return true;
    }

    // Explicit fallback agreed for samples whose stationary-point topology
    // does not yield a reliable open central curve: use the seven-region
    // minimum search rather than silently dropping the measurement.
    if (!coordinateSearch(bx, by, distances, coordinateX, coordinateY))
        return false;
    ++fallbackCount;
    return true;
}
double Car::getX() const { return coordinateX; }
double Car::getY() const { return coordinateY; }
int Car::getFallbackCount() const { return fallbackCount; }
void Car::printMessage(const std::string& message) const
{
    std::cout << message << std::endl;
}
