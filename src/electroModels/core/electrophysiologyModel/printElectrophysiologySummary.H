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
    Code snippet to print a formatted summary of the electrophysiology solver
    configuration, including myocardium, conduction networks, and ECG domains.

Author
    Simao Nieto de Castro, UCD.
\*---------------------------------------------------------------------------*/

{
    const word& myoSolver = this->dictionaries().myocardiumModel();
    {
        const electroDictionaries& dicts = this->dictionaries();
        const dictionary& myocardium = dicts.myocardium();
        const dictionary& cellModel =
            dicts.ionicPtr() ? *dicts.ionicPtr() : myocardium;

        const word advanceScheme(myocardium.lookupOrDefault<word>("electrophysicsAdvanceScheme", "staggeredElectrophysicsAdvanceScheme"));

        const label meshDim = this->mesh().nGeometricD();
        string dimStr = Foam::name(meshDim) + "D";
        if (dicts.conductionSystemPtr())
        {
            dimStr += "-1D";
        }

        string solverHeader = dimStr + " solver";
        string solverUnderline(solverHeader.size(), '-');

        Info<< nl
            << "=========================================================" << nl
            << "         _   _                                           " << nl
            << "        / \\_/ \\                                          " << nl
            << "        \\     /          Cardiac Electrophysiology       " << nl
            << "         \\   /                                           " << nl
            << "          \\_/                                            " << nl
            << "=========================================================" << nl
            << "  Advance Scheme      : " << advanceScheme << nl << nl
            << "  " << solverHeader << nl
            << "  " << solverUnderline << nl;

        // 1. Myocardium
        Info<< "  myocardium          : " << myoSolver << nl;

        if (const dictionary* blocksPtr = cellModel.findDict("ionicModels"))
        {
            for (const entry& e : *blocksPtr)
            {
                if (e.isDict())
                {
                    Info<< "    Ionic Model       : "
                        << e.dict().lookupOrDefault<word>("ionicModel", "none")
                        << " (" << e.keyword() << ")" << nl;
                }
            }
        }
        else
        {
            Info<< "    Ionic Model       : "
                << cellModel.lookupOrDefault<word>("ionicModel", "none") << nl;
        }

        if (cellModel.found("ionicHeterogeneity"))
        {
            const dictionary& het = cellModel.subDict("ionicHeterogeneity");
            const word mode = het.lookupOrDefault<word>("mode", "none");
            Info<< "    Heterogeneity     : " << mode << nl;
        }
        else
        {
            const word tissue = cellModel.lookupOrDefault<word>("tissue", "none");
            if (tissue != "none")
            {
                Info<< "    Tissue Region     : " << tissue << nl;
            }
        }

        // 2. Conduction networks
        if (const dictionary* networksPtr = dicts.conductionSystemPtr())
        {
            for (const entry& e : *networksPtr)
            {
                if (!e.isDict())
                {
                    continue;
                }

                const word condName = e.keyword();
                const dictionary& condDict = e.dict();
                const word innerSolver = condDict.lookupOrDefault<word>("conductionSystemSolver", "monodomain1DSolver");
                const dictionary& condIonic = condDict.subOrEmptyDict("ionic");
                const word cIonic = condIonic.lookupOrDefault<word>("ionicModel", "none");

                string padCond("  " + condName);
                while(padCond.size() < 22) padCond += " ";

                Info<< nl << padCond.c_str() << ": " << innerSolver << nl;
                if (cIonic != "none")
                {
                    Info<< "    Ionic Model       : " << cIonic << nl;
                }

                if (condIonic.found("ionicHeterogeneity"))
                {
                    const dictionary& het = condIonic.subDict("ionicHeterogeneity");
                    const word mode = het.lookupOrDefault<word>("mode", "none");
                    Info<< "    Heterogeneity     : " << mode << nl;
                }
                else
                {
                    const word cTissue = condIonic.lookupOrDefault<word>("tissue", "none");
                    if (cTissue != "none")
                    {
                        Info<< "    Tissue Region     : " << cTissue << nl;
                    }
                }
            }
        }

        // 3. Torso
        if (dicts.torsoCoupling() != torsoCoupling::type::none)
        {
            Info<< nl << "  torso               : "
                << torsoCoupling::name(dicts.torsoCoupling())
                << " coupling" << nl;
        }

        // 4. ECG Domains
        if (const dictionary* ecgPtr = dicts.ecgPtr())
        {
            for (const entry& e : *ecgPtr)
            {
                if
                (
                    e.isDict()
                 && e.keyword() != "electrodePositions"
                 && !e.keyword().starts_with('_')
                )
                {
                    const word ecgName = e.keyword();
                    const dictionary& ecgDict = e.dict();
                    const word ecgSolver(ecgDict.get<word>("ecgSolver"));

                    string padEcg("  " + ecgName);
                    while(padEcg.size() < 22) padEcg += " ";

                    Info<< nl << padEcg.c_str() << ": " << ecgSolver << nl;

                    if (ecgDict.found("electrodePositions"))
                    {
                        const dictionary& leadsDict = ecgDict.subDict("electrodePositions");
                        wordList leads = leadsDict.toc();
                        Info<< "    Leads             : " << leads.size() << " leads" << nl;
                    }
                }
            }
        }

        Info<< "=========================================================" << nl << endl;
    }
}
