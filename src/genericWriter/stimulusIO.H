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

Class
    stimulusIO

Description
    Static utility class for stimulus protocol I/O operations.

Author
    Simao Nieto de Castro. All rights reserved.
\*---------------------------------------------------------------------------*/

#ifndef stimulusIO_H
#define stimulusIO_H

#include "scalarField.H"
#include "dictionary.H"
#include "word.H"
#include "OFstream.H"
#include "boundBox.H"
#include "StimulusProtocolPOD.H"

namespace Foam
{

class StimulusProtocol
{
public:
    scalar stimStart;
    scalar stimPeriodS1;
    scalar stimDuration;
    scalar stimAmplitude;
    label nStim1;
    scalar stimPeriodS2;
    label nStim2;

    StimulusProtocol()
    :
        stimStart(0.0),
        stimPeriodS1(0.0),
        stimDuration(0.0),
        stimAmplitude(0.0),
        nStim1(0),
        stimPeriodS2(0.0),
        nStim2(0)
    {}
};

class ExternalStimulusProtocol
{
public:
    List<boundBox> boxes;
    List<scalar> startTimes;
    List<scalar> durations;
    List<scalar> intensities;

    ExternalStimulusProtocol()
    :
        boxes(0),
        startTimes(0),
        durations(0),
        intensities(0)
    {}
};

class stimulusIO
{
public:

    // Load single-cell S1/S2 protocol from "singleCellStimulus"
    // sub-dictionary. If the sub-dictionary is absent, default to a
    // no-stimulus protocol (all zeros).
    static StimulusProtocol loadStimulusProtocol
    (
        const dictionary& dict
    );

    static void loadStimulusProtocol
    (
        const dictionary& dict,
        scalarField& C,
        label stim_start,
        label stim_period_S1,
        label stim_duration,
        label stim_amplitude,
        label nstim1,
        label stim_period_S2,
        label nstim2
    );

    static scalar computeStimulus
    (
        scalar t,
        const StimulusProtocol& stim
    );

    static scalar computeStimulus
    (
        scalar t,
        scalar stim_start,
        scalar stim_period_S1,
        scalar stim_duration,
        scalar stim_amplitude,
        label  nstim1,
        scalar stim_period_S2,
        label  nstim2
    );

    // Return true when any S1/S2 pacing branch can generate a non-zero pulse.
    static bool hasActiveStimulus(const StimulusProtocol& stim);

    // Read the stimulus boxes of dict: the lists stimulusLocationMinList
    // and stimulusLocationMaxList when present, otherwise the single box
    // stimulusLocationMin/stimulusLocationMax.
    static void readStimulusBoxes
    (
        const dictionary& dict,
        List<boundBox>& boxes
    );

    // Parse external spatial stimulus entries from "externalStimulus".
    // If the sub-dictionary is absent, returns an empty protocol.
    static ExternalStimulusProtocol loadExternalStimulusProtocol
    (
        const dictionary& dict
    );

    static word protocolSuffix(const dictionary& dict);

    //- Time inside (on) or after (off) the first pulse of a single-pulse protocol
    static inline scalar localPulseTime(const StimulusProtocol& s, bool on)
    {
        return s.stimStart + (on ? 0.5 : 1.5)*s.stimDuration;
    }

    static inline StimulusProtocolPOD toPOD(const StimulusProtocol& s)
    {
        StimulusProtocolPOD p;
        p.stimStart = static_cast<double>(s.stimStart);
        p.stimPeriodS1 = static_cast<double>(s.stimPeriodS1);
        p.stimDuration = static_cast<double>(s.stimDuration);
        p.stimAmplitude = static_cast<double>(s.stimAmplitude);
        p.stimPeriodS2 = static_cast<double>(s.stimPeriodS2);
        p.nStim1 = static_cast<int>(s.nStim1);
        p.nStim2 = static_cast<int>(s.nStim2);
        p._pad0 = 0;
        return p;
    }

};

} // namespace Foam
#endif
