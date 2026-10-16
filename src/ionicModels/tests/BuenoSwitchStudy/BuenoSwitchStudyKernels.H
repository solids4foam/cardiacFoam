#pragma once
#include "StimulusProtocolPOD.H"
#include <cstdint>
struct BuenoStudyProtocol
{
    Foam::StimulusProtocolPOD stimulus;
    double dt;
    std::uint64_t offset;
    int steps;
    int stride;
    int euler;
};
// Test-only long cell trajectories; production launches are tested separately.
void launchBuenoStudyCells(const double* constants,const double* initial,
    const BuenoStudyProtocol* protocols,int n,double* voltage,double* current,
    double* finalStates,int* failures);
void launchBuenoStudyThresholds(const double* constants,const double* initial,
    int n,double dt,double* brackets,int* failures);
