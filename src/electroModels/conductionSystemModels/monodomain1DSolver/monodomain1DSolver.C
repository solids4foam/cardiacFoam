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

    // ---- Step 1: Reaction Step ----
    scalarField localVm(nLocal);
    for (label i = 0; i < nLocal; ++i)
    {
        localVm[i] = Vm[localStart + i];
    }

    scalarField localIion(nLocal, 0.0);

    // Integrate ODEs for the full timestep for the local partition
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

    // ---- Step 2: Applied current ----
    appliedCurrentBuffer_.setSize(N);
    domain.assembleAppliedCurrent(t0, appliedCurrentBuffer_);

    // ---- Step 3: Diffusion Step using O(N) Hines Algorithm ----
    //
    // Finite-volume cable equation on a graph:
    //
    //   dV_i/dt =
    //       (1/(chi*Cm*controlLength_i))
    //         * sum_e sigma_e/L_e * (V_j - V_i)
    //     - Iion_i + Iapp_i/(chi*Cm)
    //
    // where controlLength_i is the 1-D control volume measure assembled from
    // half of each incident edge length. For uniform spacing this reduces to
    // the usual sigma*(V_{i-1}-2V_i+V_{i+1})/dx^2 term.
    //
    // A resistive PVJ at terminal node k adds -g*(V_k - Vt) to Iapp_k, with
    // g = G/(pi*r^2*controlLength_k) and V_k at the new level, so the charge
    // the node loses is the junction current the tissue receives.
    const scalar chiCm = domain.chi() * domain.Cm();

    if (controlLength_.size() != N)
    {
        buildGraphCoefficients(domain);
    }

    const labelList& edgeA = domain.edgeStartNodes();
    const labelList& edgeB = domain.edgeEndNodes();

    // Access the topology we built in conductionGraph
    const labelList& parent = domain.graph().parentList;
    const labelList& reverseOrder = domain.graph().reverseOrder;
    const labelList& forwardOrder = domain.graph().orderList;

    scalarField& diag = diag_;               // Main diagonal
    scalarField& rhs = rhs_;                 // Right-hand side
    scalarField& parentCoeff = parentCoeff_; // Matrix row child -> column parent
    scalarField& childCoeff = childCoeff_;   // Matrix row parent -> column child
    const scalarField& controlLength = controlLength_;

    diag = 1.0;

    // 3a. Assemble finite-volume matrix coefficients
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

        // The child node stores the off-diagonal parent link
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

    // 3b. Assemble RHS. The ionic model computes Iion during the reaction
    // sub-step, but Vm is not advanced inside the ODE solver for monodomain
    // runs, so Iion must still enter the membrane balance here.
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

    // 3c. Forward Sweep (Bottom-up: Leaves to Root)
    // Iterate through reverseOrder, skipping the last element (which is the root)
    for (label i = 0; i < N - 1; i++)
    {
        label c = reverseOrder[i]; // Child
        label p = parent[c];       // Parent

        scalar factor = childCoeff[c] / diag[c];
        diag[p] -= factor * parentCoeff[c];
        rhs[p]  -= factor * rhs[c];
    }

    // 3d. Backward Sweep (Top-down: Root to Leaves)
    // Solve the root node first
    label root = forwardOrder[0];
    Vm[root] = rhs[root] / diag[root];

    // Propagate the exact solution down to the leaves
    for (label i = 1; i < N; i++)
    {
        label c = forwardOrder[i];
        label p = parent[c];

        Vm[c] = (rhs[c] - parentCoeff[c] * Vm[p]) / diag[c];
    }

    // Record first activation time for each node that crosses the threshold.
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
