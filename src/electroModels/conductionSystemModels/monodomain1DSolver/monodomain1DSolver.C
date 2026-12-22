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

#include "monodomain1DSolver.H"
#include "conductionSystemDomain.H"
#include "ionicModel.H"
#include "addToRunTimeSelectionTable.H"

namespace Foam
{

defineTypeNameAndDebug(monodomain1DSolver, 0);
addToRunTimeSelectionTable
(
    conductionSystemSolver,
    monodomain1DSolver,
    dictionary
);

void monodomain1DSolver::buildGraphCoefficients
(
    const conductionSystemDomain& domain
)
{
    const conductionGraph& G = domain.graph();
    const label N = G.nNodes;
    const labelList& edgeA = G.edgeNodeA;
    const labelList& edgeB = G.edgeNodeB;
    const scalarField& edgeLength = G.edgeLengths;
    const scalarField& edgeConductance = G.edgeConductances;
    const labelList& parent = G.parentList;

    controlLength_.setSize(N);
    controlLength_ = Zero;

    forAll(edgeA, edgeI)
    {
        controlLength_[edgeA[edgeI]] += 0.5*edgeLength[edgeI];
        controlLength_[edgeB[edgeI]] += 0.5*edgeLength[edgeI];
    }

    forAll(controlLength_, nodeI)
    {
        if (controlLength_[nodeI] <= SMALL)
        {
            FatalErrorInFunction
                << "Node " << nodeI
                << " has zero 1D control length. The cable discretisation "
                << "requires every node to be connected to at least one edge."
                << exit(FatalError);
        }
    }

    edgeCoeff_.setSize(edgeA.size());
    edgeStartIsChild_.setSize(edgeA.size());

    forAll(edgeA, edgeI)
    {
        const label nodeA = edgeA[edgeI];
        const label nodeB = edgeB[edgeI];

        edgeCoeff_[edgeI] = edgeConductance[edgeI]/edgeLength[edgeI];

        if (parent[nodeA] == nodeB)
        {
            edgeStartIsChild_[edgeI] = true;
        }
        else if (parent[nodeB] == nodeA)
        {
            edgeStartIsChild_[edgeI] = false;
        }
        else
        {
            FatalErrorInFunction
                << "Edge " << edgeI << " connecting nodes " << nodeA
                << " and " << nodeB
                << " is inconsistent with the rooted tree topology."
                << exit(FatalError);
        }
    }

    diag_.setSize(N);
    rhs_.setSize(N);
    parentCoeff_.setSize(N);
    childCoeff_.setSize(N);
    parentCoeff_ = Zero;
    childCoeff_ = Zero;
}


void monodomain1DSolver::advance
(
    conductionSystemDomain& domain,
    scalar t0,
    scalar dt
)
{
    scalarField& Vm = domain.membranePotential();
    scalarField& Iion = domain.ionicCurrent();
    const label N = Vm.size();

    const label localStart = domain.localStartNode();
    const label nLocal = domain.nLocalNodes();

    scalarField localVm(nLocal);
    for (label i = 0; i < nLocal; ++i)
    {
        localVm[i] = Vm[localStart + i];
    }

    scalarField localIion(nLocal, 0.0);

    if (nLocal > 0)
    {
        domain.ionicModelRef().advanceReaction(t0, dt, localVm, localIion);
    }

    Iion = 0.0;
    for (label i = 0; i < nLocal; ++i)
    {
        Iion[localStart + i] = localIion[i];
    }
    reduce(Iion.begin(), Iion.size(), sumOp<scalar>(), UPstream::msgType(), UPstream::worldComm);

    appliedCurrentBuffer_.setSize(N);
    domain.assembleAppliedCurrent(t0, appliedCurrentBuffer_);

    const scalar chiCm = domain.chi() * domain.Cm();

    if (controlLength_.size() != N)
    {
        buildGraphCoefficients(domain);
    }

    const labelList& edgeA = domain.edgeStartNodes();
    const labelList& edgeB = domain.edgeEndNodes();

    const labelList& parent = domain.graph().parentList;
    const labelList& reverseOrder = domain.graph().reverseOrder;
    const labelList& forwardOrder = domain.graph().orderList;

    scalarField& diag = diag_;
    scalarField& rhs = rhs_;
    scalarField& parentCoeff = parentCoeff_;
    scalarField& childCoeff = childCoeff_;
    const scalarField& controlLength = controlLength_;

    diag = 1.0;

    forAll(edgeA, edgeI)
    {
        label nodeA = edgeA[edgeI];
        label nodeB = edgeB[edgeI];

        const scalar edgeCoeff = edgeCoeff_[edgeI];

        const scalar coeffA =
            dt*edgeCoeff/(chiCm*controlLength[nodeA]);

        const scalar coeffB =
            dt*edgeCoeff/(chiCm*controlLength[nodeB]);

        diag[nodeA] += coeffA;
        diag[nodeB] += coeffB;

        if (edgeStartIsChild_[edgeI])
        {
            parentCoeff[nodeA] = -coeffA;
            childCoeff[nodeA] = -coeffB;
        }
        else
        {
            parentCoeff[nodeB] = -coeffB;
            childCoeff[nodeB] = -coeffA;
        }
    }

    for (label i = 0; i < N; i++)
    {
        rhs[i] =
            Vm[i]
          - dt*Iion[i]
          + dt*appliedCurrentBuffer_[i]/chiCm;
    }

    const labelList& terminals = domain.terminalNodes();
    const scalarField& junctionCoeffs = domain.terminalJunctionCoeffs();
    const scalarField& junctionTissueVm = domain.terminalTissueVm();
    forAll(terminals, i)
    {
        if (junctionCoeffs[i] > 0)
        {
            const scalar coeff = dt*junctionCoeffs[i]/chiCm;
            diag[terminals[i]] += coeff;
            rhs[terminals[i]] += coeff*junctionTissueVm[i];
        }
    }

    for (label i = 0; i < N - 1; i++)
    {
        label c = reverseOrder[i];
        label p = parent[c];

        scalar factor = childCoeff[c] / diag[c];
        diag[p] -= factor * parentCoeff[c];
        rhs[p]  -= factor * rhs[c];
    }

    label root = forwardOrder[0];
    Vm[root] = rhs[root] / diag[root];

    for (label i = 1; i < N; i++)
    {
        label c = forwardOrder[i];
        label p = parent[c];

        Vm[c] = (rhs[c] - parentCoeff[c] * Vm[p]) / diag[c];
    }

    scalarField& actTime = domain.activationTime();
    const scalar tNew = t0 + dt;
    for (label i = 0; i < N; i++)
    {
        if (actTime[i] < 0.0 && Vm[i] >= activationVmThreshold_)
        {
            actTime[i] = tNew;
        }
    }

    domain.reportAdvanceDiagnostics(t0, dt);
}

} // End namespace Foam
