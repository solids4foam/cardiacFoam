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
    unsigned links = 0;       // selected optional exchanges
    unsigned prescribed = 0;  // external signal providers
    std::function<void(label, cellOdeCoupling&)> sample;
    unsigned outputs = 0;     // requested observations
    label first = 0;
    label lanes = 1;
    label groups = 1;
    bool uniform = false;     // broadcast model parameters from point zero
};

// Local mathematical evaluator. Components outlive this non-owning assembly.
// Point selection and integration are responsibilities of the caller.
class cellOdeSystem
{
    struct block
    {
        const cellOdeModel* model;
        label offset;
        unsigned required;
        const labelList* pointMap;
        label point(label i) const { return pointMap ? (*pointMap)[i] : i; }
    };
    std::vector<block> blocks_, order_, observations_;
    const unsigned links_;
    label width_ = 0;

public:
    cellOdeSystem
    (
        const std::vector<const cellOdeModel*>& models,
        const cellOdeLayout& layout
    );

    label size() const { return width_; }
    void evaluateBatch(cellBatch batch) const;
    void initialise(label point, scalarField& y) const;

    cellOdeCoupling evaluate
    (
        label point, scalar t, const scalarField& y, scalarField& rates,
        const cellOdeInputs& input, bool observeOnly = false, cellGate* gates = nullptr
    ) const;
};

}
#endif
