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

\*---------------------------------------------------------------------------*/

#ifndef cellOdeSystem_H
#define cellOdeSystem_H

#include "cellOdeModel.H"
#include <vector>
#include <functional>

namespace Foam
{

struct cellOdeLayout
{
    std::vector<cellStateView> storage;
    unsigned exchanges = 0;       // selected optional exchanges
    unsigned prescribed = 0;  // external signal providers
    std::function<void(label, cellSignals&)> sample;
    label points = 0;
    //- Points advanced together by a fixed-step plan
    label batch = 1;
    //- A fixed-step plan advances all the points on the device
    bool device = false;
};

// Local mathematical evaluator. Components outlive this non-owning assembly.
// Point selection and integration are responsibilities of the caller.
class cellOdeSystem
{
    struct block
    {
        const cellOdeModel* model;
        size_t index;
        label offset;
        unsigned required;
        cellStateView view;
        label point(label i) const { return view.point(i); }
    };
    std::vector<block> blocks_, order_, observations_;
    const unsigned exchanges_;
    label width_ = 0;

public:
    cellOdeSystem
    (
        const std::vector<const cellOdeModel*>& models,
        const cellOdeLayout& layout
    );

    label size() const { return width_; }
    void evaluateBatch(cellBatch batch) const;
    //- Advance block b of a range over h with its model's own update
    void advanceBatch
    (
        size_t b, cellBatch batch, scalar h, cellOdeMethods::method m
    ) const;

    //- Device counterparts of evaluateBatch and advanceBatch; maps holds
    //  each block's device point map
    void evaluateDevice
    (
        cellDeviceBatch batch, const std::vector<const int*>& maps
    ) const;
    void advanceDevice
    (
        size_t b, cellDeviceBatch batch, const std::vector<const int*>& maps,
        scalar h, cellOdeMethods::method m
    ) const;
    cellSignals evaluate
    (
        label point, scalar t, const scalarField& y, scalarField& rates,
        const cellOdeInputs& input, bool observeOnly = false
    ) const;
};

}
#endif
