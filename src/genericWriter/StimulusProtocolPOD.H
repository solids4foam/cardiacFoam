/*---------------------------------------------------------------------------*\
License
    This file is part of cardiacFoam.

    cardiacFoam is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation, either version 3 of the License, or (at your
    option) any later version.

    cardiacFoam is distributed in the hope that it will be useful, but
    WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
    General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with cardiacFoam.  If not, see <http://www.gnu.org/licenses/>.

Description
    Plain-data copy of Foam::StimulusProtocol and its evaluation, for host and
    device code.

Author
    Simao Nieto de Castro, UCD.
\*---------------------------------------------------------------------------*/

#ifndef StimulusProtocolPOD_H
#define StimulusProtocolPOD_H

#include <cmath>

// Host/device qualifier: empty on host-only builds
#if defined(__CUDACC__) || defined(__HIPCC__)
    #define CARDIAC_HOST_DEVICE __host__ __device__
#else
    #define CARDIAC_HOST_DEVICE
#endif

namespace Foam
{

//- Trivially-copyable mirror of Foam::StimulusProtocol for device kernels
struct StimulusProtocolPOD
{
    double stimStart;     // (ms) onset of S1 train
    double stimPeriodS1;  // (ms) S1-S1 cycle length
    double stimDuration;  // (ms) pulse width
    double stimAmplitude; // pulse amplitude (sign convention: applied as -amp)
    double stimPeriodS2;  // (ms) S2-S2 cycle length (optional)
    int    nStim1;        // number of S1 pulses
    int    nStim2;        // number of S2 pulses
    int    _pad0;         // reserved, keep 8-byte alignment
};

static_assert
(
    sizeof(StimulusProtocolPOD) == 5*sizeof(double) + 4*sizeof(int),
    "StimulusProtocolPOD size unexpected - check padding"
);

//- Same result as stimulusIO::computeStimulus, callable on host and
//  device; the two implementations must stay identical
CARDIAC_HOST_DEVICE inline double computeStimulusPOD
(
    const double t,
    const StimulusProtocolPOD& s
)
{
    double Istim = 0.0;

    if (s.stimPeriodS1 > 0.0 && s.nStim1 > 0)
    {
        const double tp = t - s.stimStart;
        const int k = static_cast<int>(std::floor(tp / s.stimPeriodS1 + 0.5));
        const double phase = tp - k * s.stimPeriodS1;

        if (k >= 0 && k < s.nStim1 && phase >= 0.0 && phase <= s.stimDuration)
        {
            Istim = -s.stimAmplitude;
        }
    }

    if (Istim == 0.0 && s.stimPeriodS2 > 0.0 && s.nStim2 > 0)
    {
        const double tAnchor =
            s.nStim1 > 0
          ? s.stimStart + s.stimPeriodS1*static_cast<double>(s.nStim1 - 1)
          : s.stimStart - s.stimPeriodS2;
        const double tp = t - tAnchor;
        const int k = static_cast<int>(std::floor(tp / s.stimPeriodS2 + 0.5));
        const double phase = tp - k * s.stimPeriodS2;

        if (k >= 1 && k <= s.nStim2 && phase >= 0.0 && phase <= s.stimDuration)
        {
            Istim = -s.stimAmplitude;
        }
    }

    return Istim;
}

} // End namespace Foam

#endif

// ************************************************************************* //
