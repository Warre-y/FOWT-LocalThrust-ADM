/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2020 ENERCON GmbH
    Copyright (C) 2018-2022 OpenCFD Ltd
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "actuationDiskSourceBF.H"
#include "geometricOneField.H"
#include "cellSet.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace fv
{
    defineTypeNameAndDebug(actuationDiskSourceBF, 0);
    addToRunTimeSelectionTable(option, actuationDiskSourceBF, dictionary);
}
}


const Foam::Enum
<
    Foam::fv::actuationDiskSourceBF::forceMethodType
>
Foam::fv::actuationDiskSourceBF::forceMethodTypeNames
({
    { forceMethodType::FROUDE, "Froude" },
    { forceMethodType::VARIABLE_SCALING, "variableScaling" },
    { forceMethodType::LOCAL_THRUST, "localThrust" },
});


const Foam::Enum
<
    Foam::fv::actuationDiskSourceBF::monitorMethodType
>
Foam::fv::actuationDiskSourceBF::monitorMethodTypeNames
({
    { monitorMethodType::POINTS, "points" },
    { monitorMethodType::CELLSET, "cellSet" },
});


// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //

void Foam::fv::actuationDiskSourceBF::writeFileHeader(Ostream& os)
{
    writeFile::writeHeader(os, "Actuation disk source");
    writeFile::writeCommented(os, "Time");
    writeFile::writeCommented(os, "Uref");
    writeFile::writeCommented(os, "Cp");
    writeFile::writeCommented(os, "Ct");

    if (forceMethod_ == forceMethodType::FROUDE)
    {
        writeFile::writeCommented(os, "a");
        writeFile::writeCommented(os, "T");
    }
    else if (forceMethod_ == forceMethodType::VARIABLE_SCALING)
    {
        writeFile::writeCommented(os, "Udisk");
        writeFile::writeCommented(os, "CpStar");
        writeFile::writeCommented(os, "CtStar");
        writeFile::writeCommented(os, "T");
        writeFile::writeCommented(os, "P");
    }

    else if (forceMethod_ == forceMethodType::LOCAL_THRUST)
    {
        writeFile::writeCommented(os, "Udisk");
        // writeFile::writeCommented(os, "CpStar");
        // writeFile::writeCommented(os, "CtStar");
        writeFile::writeCommented(os, "T");
        writeFile::writeCommented(os, "P");
    }

    writeFile::writeCommented(os, "diskDir");

    os  << endl;
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::fv::actuationDiskSourceBF::setMonitorCells(const dictionary& dict)
{
    switch (monitorMethod_)
    {
        case monitorMethodType::POINTS:
        {
            Info<< "    - selecting cells using points" << endl;

            labelHashSet selectedCells;

            List<point> monitorPoints;

            const dictionary* coeffsDictPtr = dict.findDict("monitorCoeffs");
            if (coeffsDictPtr)
            {
                coeffsDictPtr->readIfPresent("points", monitorPoints);
            }
            else
            {
                monitorPoints.resize(1);
                dict.readEntry("upstreamPoint", monitorPoints.first());
            }

            for (const point& p : monitorPoints)
            {
                const label celli = mesh_.findCell(p);

                const bool found = (celli >= 0);

                if (found)
                {
                    selectedCells.insert(celli);
                }

                if (!returnReduceOr(found))
                {
                    WarningInFunction
                        << "No owner cell found for point "
                        << p << endl;
                }
            }

            monitorCells_ = selectedCells.sortedToc();
            break;
        }
        case monitorMethodType::CELLSET:
        {
            Info<< "    - selecting cells using cellSet "
                << zoneName() << endl;

            monitorCells_ = cellSet(mesh_, zoneName()).sortedToc();
            break;
        }
        default:
        {
            FatalErrorInFunction
                << "Unknown type for monitoring of incoming velocity"
                << monitorMethodTypeNames[monitorMethod_]
                << ". Valid monitor method types : "
                << monitorMethodTypeNames
                << exit(FatalError);
        }
    }
}

//-- myOwnFunction

Foam::vectorField Foam::fv::actuationDiskSourceBF::calcMeshVelocity() const
{
    vectorField Umesh_cells(mesh_.nCells(), Zero);

    if (!mesh_.moving())
    {
        return Umesh_cells;
    }

    // ---- Types matching tabulated6DoFMotion internals ----
    typedef Vector2D<vector> translationRotationVectors;
    typedef Tuple2<scalar, translationRotationVectors> timeValueEntry;

    // ---- Read dynamicMeshDict ----
    const IOdictionary& dynDict =
        mesh_.lookupObject<IOdictionary>("dynamicMeshDict");

    const dictionary& motionCoeffs =
        dynDict.subDict("tabulated6DoFMotionCoeffs");

    const vector CofG = motionCoeffs.get<vector>("CofG");

    const fileName timeDataFile =
        fileName(motionCoeffs.get<fileName>("timeDataFileName")).expand();

    // ---- Parse the table ----
    IFstream dataStream(timeDataFile);

    if (!dataStream.good())
    {
        FatalErrorInFunction
            << "Cannot open tabulated motion file: " << timeDataFile
            << exit(FatalError);
    }

    List<timeValueEntry> timeValues(dataStream);

    if (timeValues.size() < 2)
    {
        FatalErrorInFunction
            << "Need at least 2 entries in motion table."
            << exit(FatalError);
    }

    // ---- Find bracketing table interval for current time ----
    const scalar t = mesh_.time().value();

    label iLow = 0;
    for (label i = 0; i < timeValues.size() - 1; ++i)
    {
        if (timeValues[i].first() <= t)
        {
            iLow = i;
        }
        else
        {
            break;
        }
    }
    iLow = min(iLow, timeValues.size() - 2);

    const scalar t0 = timeValues[iLow].first();
    const scalar t1 = timeValues[iLow + 1].first();
    const scalar dtTable = t1 - t0;

    if (dtTable < VSMALL)
    {
        FatalErrorInFunction
            << "Two consecutive table entries have identical times at index "
            << iLow << ": t = " << t0
            << exit(FatalError);
    }

    // ---- Translational velocity: exact slope of this linear segment ----
    const vector trans0 = timeValues[iLow].second()[0];
    const vector trans1 = timeValues[iLow + 1].second()[0];
    const vector Vtrans = (trans1 - trans0) / dtTable;

    // ---- Rotational velocity: exact slope, convert deg->rad ----
    const vector rot0 = timeValues[iLow].second()[1]     * degToRad();
    const vector rot1 = timeValues[iLow + 1].second()[1] * degToRad();
    const vector omega = (rot1 - rot0) / dtTable;

    // ---- Per-cell rigid-body velocity: V = Vtrans + omega x (C - CofG) ----
    for (const label celli : cells_)
    {
        const vector r = mesh_.C()[celli] - CofG;
        Umesh_cells[celli] = Vtrans + (omega ^ r);
    }

    return Umesh_cells;
}

Foam::scalar Foam::fv::actuationDiskSourceBF::A_T
(
    scalar A,
    scalar f
) const
{
const scalar logf = Foam::log10(f);

    const scalar c0  = -4.146418598422e-02;
    const scalar c1  =  2.065740387067e-01;
    const scalar c2  = -9.977482542467e-02;
    const scalar c3  =  2.429677020599e-02;
    const scalar c4  = -2.657724388281e-02;
    const scalar c5  =  6.294362277714e-02;
    const scalar c6  =  4.963116254311e-02;
    const scalar c7  =  5.379519317795e-03;
    const scalar c8  = -4.039848086319e-02;
    const scalar c9  = -1.709878360262e-01;
    const scalar c10 =  4.455538236199e-02;
    const scalar c11 = -2.535511473387e-01;
    const scalar c12 = -1.038056911482e-01;
    const scalar c13 = -5.711003261414e-02;
    const scalar c14 =  8.618930039394e-03;
    const scalar c15 =  1.901044410094e-02;

    return c0
         + c1 * A
         + c2 * A * A
         + c3 * A * A * A
         + c4 * logf
         + c5 * logf * logf
         + c6 * logf * logf * logf
         + c7 * logf * logf * logf * logf
         + c8 * A * logf
         + c9 * A * A * logf
         + c10 * A * A * A * logf
         + c11 * A * logf * logf
         + c12 * A * logf * logf * logf
         + c13 * A * A * logf * logf
         + c14 * A * A * logf * logf * logf
         + c15 * A * A * A * logf * logf;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::fv::actuationDiskSourceBF::actuationDiskSourceBF
(
    const word& name,
    const word& modelType,
    const dictionary& dict,
    const fvMesh& mesh
)
:
    fv::cellSetOption(name, modelType, dict, mesh),
    writeFile(mesh, name, modelType, coeffs_),
    forceMethod_
    (
        forceMethodTypeNames.getOrDefault
        (
            "variant",
            coeffs_,
            forceMethodType::FROUDE
        )
    ),
    monitorMethod_
    (
        monitorMethodTypeNames.getOrDefault
        (
            "monitorMethod",
            coeffs_,
            monitorMethodType::POINTS
        )
    ),
    sink_
    (
        coeffs_.getOrDefault<bool>("sink", true)
      ? 1
      : -1
    ),
    writeFileStart_(coeffs_.getOrDefault<scalar>("writeFileStart", 0)),
    writeFileEnd_(coeffs_.getOrDefault<scalar>("writeFileEnd", VGREAT)),
    diskArea_
    (
        coeffs_.getCheck<scalar>
        (
            "diskArea",
            scalarMinMax::ge(VSMALL)
        )
    ),
    diskDir_(Function1<vector>::New("diskDir", coeffs_, &mesh)),
    UvsCpPtr_(Function1<scalar>::New("Cp", coeffs_, &mesh)),
    UvsCtPtr_(Function1<scalar>::New("Ct", coeffs_, &mesh)),
    monitorCells_(),

    Ct_amplitude_
    (
        coeffs_.getOrDefault<scalar>("Ct_amplitude", 0.0)
    ),
    Ct_frequency_
    (
        coeffs_.getOrDefault<scalar>("Ct_frequency", 0.0)
    ),
    Ct_phaseOffset_
    (
        coeffs_.getOrDefault<scalar>("Ct_phaseOffset", 0.0)
    )
{
    setMonitorCells(coeffs_);
    
    //Initialization of the diagnostic field
    bodyForcePtr_.reset
    (
        new volVectorField
        (
            IOobject
            (
                "diskBodyForce",
                mesh_.time().timeName(),
                mesh_,
                IOobject::NO_READ,
                IOobject::AUTO_WRITE
            ),
            mesh_,
            dimensionedVector("zero", dimForce/dimVolume, Zero)
        )
    );

    meshVelocityPtr_.reset
    (
        new volVectorField
        (
            IOobject
            (
                "diskUmesh",
                mesh_.time().timeName(),
                mesh_,
                IOobject::NO_READ,
                IOobject::AUTO_WRITE
            ),
            mesh_,
            dimensionedVector("zero", dimVelocity, Zero)
        )
    );

    apparentVelocityPtr_.reset
    (
        new volVectorField
        (
            IOobject
            (
                "diskUapparent",
                mesh_.time().timeName(),
                mesh_,
                IOobject::NO_READ,
                IOobject::AUTO_WRITE
            ),
            mesh_,
            dimensionedVector("zero", dimVelocity, Zero)
        )
    );
    
    fieldNames_.resize(1, "U");

    fv::option::resetApplied();

    Info<< "    - creating actuation disk zone: " << this->name() << endl;

    Info<< "    - force computation method: "
        << forceMethodTypeNames[forceMethod_] << endl;

    writeFileHeader(file());

}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::vector Foam::fv::actuationDiskSourceBF::diskDir() const
{
    const scalar t = mesh_.time().timeOutputValue();
    const vector dir(diskDir_->value(t));
    const scalar magDir = Foam::mag(dir);

    if (magDir < SMALL)
    {
        FatalErrorInFunction
            << "Actuator disk surface-normal vector is zero: " << dir
            << " at time=" << t
            << exit(FatalError);
    }

    // normalised:
    return dir/magDir;
}


void Foam::fv::actuationDiskSourceBF::addSup
(
    fvMatrix<vector>& eqn,
    const label fieldi
)
{
    if (V() > VSMALL)
    {
        calc(geometricOneField(), geometricOneField(), eqn);
    }
}


void Foam::fv::actuationDiskSourceBF::addSup
(
    const volScalarField& rho,
    fvMatrix<vector>& eqn,
    const label fieldi
)
{
    if (V() > VSMALL)
    {
        calc(geometricOneField(), rho, eqn);
    }
}


void Foam::fv::actuationDiskSourceBF::addSup
(
    const volScalarField& alpha,
    const volScalarField& rho,
    fvMatrix<vector>& eqn,
    const label fieldi
)
{
    if (V() > VSMALL)
    {
        calc(alpha, rho, eqn);
    }
}


bool Foam::fv::actuationDiskSourceBF::read(const dictionary& dict)
{
    if (fv::cellSetOption::read(dict) && writeFile::read(dict))
    {
        dict.readIfPresent("sink", sink_);
        dict.readIfPresent("writeFileStart", writeFileStart_);
        dict.readIfPresent("writeFileEnd", writeFileEnd_);
        dict.readIfPresent("diskArea", diskArea_);
        if (diskArea_ < VSMALL)
        {
            FatalIOErrorInFunction(dict)
                << "Actuator disk has zero area: "
                << "diskArea = " << diskArea_
                << exit(FatalIOError);
        }

        // TBD: runTime re-reading of "diskDir" ?

        return true;
    }
    return false;
}


// ************************************************************************* //
