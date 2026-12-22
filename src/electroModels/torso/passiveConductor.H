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
    passiveConductor

Description
    Passive heart+torso conductor on the base mesh, shared by the bath and the
    lead fields.

Author
    Simao Nieto de Castro. All rights reserved.
\*---------------------------------------------------------------------------*/

#ifndef passiveConductor_H
#define passiveConductor_H

#include "volFields.H"
#include "surfaceFields.H"
#include "fvMatricesFwd.H"
#include "fvMesh.H"
#include "autoPtr.H"
#include "Switch.H"
#include "Enum.H"
#include "dictionary.H"
#include "point.H"
#include "wordList.H"
#include "scalarList.H"
#include "PtrList.H"
#include "Function1.H"
#include "scalarMatrices.H"
#include "probedOperator.H"
#include "torsoCoupling.H"

namespace Foam
{

class passiveConductor
{
public:

    //- Face conductivity of the heart-torso faces
    enum class interfaceInterpolation
    {
        //- Distance-weighted harmonic mean; standard cell gradient in the
        //  cross term
        distanceWeightedHarmonic,

        //- Conormal harmonic mean; jump-aware cell gradient in the cross
        //  term (interfaceGradient)
        conormalHarmonic
    };

    static const Enum<interfaceInterpolation> interfaceInterpolationNames;


    //- Explicit face terms of the assembled operator, for flux diagnostics
    struct faceCorrection
    {
        //- Cell gradient of psi used by the face corrections
        //  (jump-aware under conormalHarmonic)
        tmp<volVectorField> gradient;

        //- Explicit face flux added to the operator (conormalHarmonic only)
        tmp<surfaceScalarField> crossFlux;
    };


    //- The keys of torsoProperties: the single reader of these keys
    struct torsoSettings
    {
        //- Torso cellZones (cellZones, required)
        wordList cellZones;

        //- Torso scalar conductivity field name (conductivityField,
        //  required)
        word conductivityField;

        //- Face conductivity of the heart-torso faces
        //  (interfaceConductivityInterpolation, required)
        interfaceInterpolation interface;

        //- Dirichlet patches and their values
        wordList groundPatches;
        scalarList groundValues;

        //- Surface-current patches and their normal current densities (A/m^2,
        //  positive into the conductor) as Function1 of time
        wordList surfaceCurrentPatches;
        PtrList<Function1<scalar>> surfaceCurrents;

        //- phiERefPoint and the value pinned at its cell, both required
        //  without ground patches; not read (zero) with ground patches
        point phiERefPoint;
        scalar phiEReferenceValue;

        //- Read from dict; every ground and surface-current patch must be a patch of
        //  mesh, in one list only
        static torsoSettings read
        (
            const fvMesh& mesh,
            const dictionary& dict
        );

        //- True when no ground patch fixes the constant of the potential,
        //  which is then pinned at phiERefPoint
        bool pinsReference() const
        {
            return groundPatches.empty();
        }

        //- True when every surface current is a constant Function1 (a
        //  plain number, constant or zero)
        bool constantSurfaceCurrents() const;

        //- The surface currents at time t, in the order of
        //  surfaceCurrentPatches
        scalarList surfaceCurrentValues(const scalar t) const;

        //- Patch types of the potential on mesh: fixedValue on ground patches,
        //  fixedGradient on surface-current patches if surfaceCurrents
        wordList patchTypes
        (
            const fvMesh& mesh,
            const bool surfaceCurrents
        ) const;

        //- Set the ground values on the ground patches of psi
        void setGroundValues(volScalarField& psi) const;
    };


private:

    const fvMesh& baseMesh_;
    const fvMesh& heartMesh_;

    // Heart fields (non-owning).
    const volTensorField& Gi_;
    const volScalarField& sealingField_;

    // Torso block: zones, conductivity, interface, boundary data and
    // reference.
    const torsoSettings torso_;

    const Switch sealedHeartBoundary_;

    // Jump-aware gradient passes of the corrections (conormalHarmonic),
    // 0 otherwise
    label nInterfaceGradientCorrectors_;

    // The coupling this conductor serves (bath or leadField)
    const torsoCoupling::type coupling_;

    // Heart side of heart-torso faces: Gi + Ge (leadField), Ge (bath)
    const bool totalWallConductivity_;

    // Gi + Ge on the heart side of heart-torso faces for coupling, fatal for
    // none
    static bool totalWallConductivity(const torsoCoupling::type coupling);

    // Register the base-mesh fields with the base mesh.
    const bool registerFields_;

    // Heart -> base cell and face maps.
    labelList heartCellToBaseCell_;
    labelList heartFaceToBaseFace_;

    // Conductivity coefficients on the BASE mesh.
    autoPtr<volTensorField> sigmaTotalPtr_;     // sigma_i+sigma_e in heart, sigma_b in torso
    autoPtr<volTensorField> sigmaIglobalPtr_;   // sigma_i in heart, 0 in torso

    // Extracellular/torso face coefficient of the base-mesh operator.
    autoPtr<surfaceTensorField> sigmaExtracellularfPtr_;

    // Pinned base cell on its owning processor; -1 elsewhere and when
    // ground patches fix the constant.
    label referenceCell_;

    // Wall layer of the heart-torso faces (transferWallLayer): row coefficients
    // built at the first call; build and gather are collective
    mutable bool wallTransferBuilt_;

    // Heart wall cells and, per wall cell, its value and gradient stencil rows
    // (compact stencil indices)
    mutable labelList wallCell_;
    mutable labelList wallValueStart_;
    mutable labelList wallValueIndex_;
    mutable labelList wallGradientStart_;
    mutable labelList wallGradientIndex_;
    mutable labelList wallRowStart_;

    // Internal heart-torso faces: heart and torso base cells and the wall
    // cell of the heart side
    mutable labelList internalLayerHeart_;
    mutable labelList internalLayerTorso_;
    mutable labelList internalLayerWall_;

    // Coupled faces: heart-side cell, face slot and wall cell; torso-side cell
    // and slot
    mutable labelList coupledLayerHeart_;
    mutable labelList coupledLayerSlot_;
    mutable labelList coupledLayerWall_;
    mutable labelList coupledReceiveCell_;
    mutable labelList coupledReceiveSlot_;

    // Row coefficients of every layer face, internal faces first: value
    // rows (scaled), then the x, y and z rows of each gradient entry
    mutable labelList layerCoeffStart_;
    mutable scalarList layerCoeff_;

    // Build and check the heart -> base cell and face maps.
    void buildHeartScatterMap
    (
        const labelUList& heartCellMap,
        const labelUList& heartFaceMap
    );

    // Assemble sigmaTotal and sigmaIglobal from heart conductivities and
    // the torso cellZone scalar conductivities.
    void assembleConductivities
    (
        const volTensorField& Ge,
        const volScalarField& torsoConductivity
    );

    // Cell gradient of psi of the conormalHarmonic corrections: the
    // standard gradient refined by the jump-aware passes
    tmp<volVectorField> jumpAwareGradient(const volScalarField& psi) const;

    // Move the share w = kT/(kH + kT) of the wall layer S.Gi.grad(Vm) of each
    // heart-torso face from the heart cell to the torso cell (leadField)
    void transferWallLayer
    (
        const volScalarField& Vm,
        volScalarField& rhsGlobal
    ) const;

    // Build the wall layer: quadratic fit of each heart wall cell (fatal if
    // undetermined) and row coefficients of each face
    void buildWallTransfer(const fvMesh& heartMesh) const;

    // Torso operator with conormalHarmonic heart-torso faces
    tmp<fvScalarMatrix> conormalOperator
    (
        volScalarField& psi,
        const volScalarField* source,
        faceCorrection* correction
    ) const;

    // Torso operator with distanceWeightedHarmonic heart-torso faces:
    // tensor Laplacian and stabilisation, then the source
    tmp<fvScalarMatrix> harmonicOperator
    (
        volScalarField& psi,
        const volScalarField* source,
        faceCorrection* correction
    ) const;

    // Add the heart intracellular block, assembled on heartPsi, to the
    // base-mesh matrix through the heart -> base maps
    void addHeartBlock(fvScalarMatrix& eqn, volScalarField& heartPsi) const;


public:

    //- Name of the potential on the base and heart meshes
    static const word potentialName;

    //- Gradient fields whose schemes enter the operator: grad(phiE) and
    //  grad(phiE.component(0))
    static wordList gradientNames();

    //- Extracellular/torso face conductivity on all faces, from sigmaTotal,
    //  sigmaIntracellular and the heart cells
    static tmp<surfaceTensorField> faceConductivity
    (
        const volTensorField& sigmaTotal,
        const volTensorField& sigmaIntracellular,
        const labelUList& heartCells,
        const bool totalWallConductivity,
        const bool registerObject
    );


    //- Construct from the meshes, maps, Gi, Ge, torso block, seal flag and heart
    //  Vm; coupling sets the heart wall side (bath: Ge, leadField: Gi + Ge)
    passiveConductor
    (
        const fvMesh& baseMesh,
        const fvMesh& heartMesh,
        const labelUList& heartCellMap,
        const labelUList& heartFaceMap,
        const volTensorField& Gi,
        const volTensorField& Ge,
        const torsoSettings& torso,
        const Switch sealedHeartBoundary,
        const volScalarField& sealingField,
        const torsoCoupling::type coupling,
        const bool registerFields = true
    );

    passiveConductor(const passiveConductor&) = delete;
    void operator=(const passiveConductor&) = delete;

    ~passiveConductor() = default;


    //- Assemble A psi for the base unknown psi and its heart companion, with the
    //  optional source and explicit face correction
    tmp<fvScalarMatrix> assemble
    (
        volScalarField& psi,
        volScalarField& heartPsi,
        const volScalarField* source = nullptr,
        faceCorrection* correction = nullptr
    ) const;

    //- Set the heart companion heartPsi to the base values of psi in the
    //  heart cells and correct its boundary conditions
    void fillHeart(const volScalarField& psi, volScalarField& heartPsi) const;

    //- Set the surface-current gradients I(t)/(n.sigmaTotal.n) on psi; fatal for
    //  a non-positive normal conductivity
    void setSurfaceCurrents(volScalarField& psi, const scalar t) const;

    //- Pin the reference cell to value (no-op when ground patches fix the
    //  constant)
    void applyReference(fvScalarMatrix& eqn, const scalar value) const;

    //- Stencil of the explicit part as probedOperator hops, outermost first
    List<probedOperator::hop> explicitStencil() const;

    //- Base cells whose gradient stencil reaches beyond the face neighbours
    boolList explicitStencilPointCells() const;

    //- Heart source b = -laplacian(insulated Gi, Vm) on the base mesh, with the
    //  wall layer shared with the torso cells under leadField
    tmp<volScalarField> heartSource(const volScalarField& Vm) const;

    //- Local torso cells that share a heart-torso face (internal or
    //  coupled) with a heart cell
    labelList wallTorsoCells() const;

    //- The torsoProperties the conductor is built from
    const torsoSettings& torso() const
    {
        return torso_;
    }

    //- Pinned base cell on its owning processor; -1 elsewhere and when
    //  ground patches fix the constant
    label referenceCell() const
    {
        return referenceCell_;
    }

    const labelList& heartCellToBaseCell() const
    {
        return heartCellToBaseCell_;
    }

    //- Gi+Ge in heart cells, sigma_b in torso cells
    const volTensorField& sigmaTotal() const
    {
        return sigmaTotalPtr_();
    }

    //- Gi in heart cells, 0 in torso cells
    const volTensorField& sigmaIntracellular() const
    {
        return sigmaIglobalPtr_();
    }

    //- Jump-aware gradient passes of the corrections (conormalHarmonic),
    //  0 otherwise
    label nInterfaceGradientCorrectors() const
    {
        return nInterfaceGradientCorrectors_;
    }

    //- The coupling this conductor serves (bath or leadField)
    torsoCoupling::type coupling() const
    {
        return coupling_;
    }
};

} // End namespace Foam

#endif

// ************************************************************************* //
