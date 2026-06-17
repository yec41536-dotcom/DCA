/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Kistler two-branch dynamic contact-angle BC
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM/boilingFoam user extensions.
\*---------------------------------------------------------------------------*/

#include "dynamicKistlerPositiveCaBranchV1AlphaContactAngleFvPatchScalarField.H"

#include "addToRunTimeSelectionTable.H"
#include "fvPatchFieldMapper.H"
#include "mathematicalConstants.H"
#include "volMesh.H"
#include "Time.H"
#include "Pstream.H"
#include "PstreamReduceOps.H"

namespace Foam
{

// Constructors

dynamicKistlerPositiveCaBranchV1AlphaContactAngleFvPatchScalarField::
dynamicKistlerPositiveCaBranchV1AlphaContactAngleFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    alphaContactAngleTwoPhaseFvPatchScalarField(p, iF),
    thetaA_(0),
    thetaR_(0),
    theta0_(0),
    mu_(0),
    sigma_(0),
    uSmall_(SMALL),
    debugInfo_(false),
    debugInterval_(1),
    lastDebugTimeIndex_(-1)
{}


dynamicKistlerPositiveCaBranchV1AlphaContactAngleFvPatchScalarField::
dynamicKistlerPositiveCaBranchV1AlphaContactAngleFvPatchScalarField
(
    const dynamicKistlerPositiveCaBranchV1AlphaContactAngleFvPatchScalarField& acpsf,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    alphaContactAngleTwoPhaseFvPatchScalarField(acpsf, p, iF, mapper),
    thetaA_(acpsf.thetaA_),
    thetaR_(acpsf.thetaR_),
    theta0_(acpsf.theta0_),
    mu_(acpsf.mu_),
    sigma_(acpsf.sigma_),
    uSmall_(acpsf.uSmall_),
    debugInfo_(acpsf.debugInfo_),
    debugInterval_(acpsf.debugInterval_),
    lastDebugTimeIndex_(-1)
{}


dynamicKistlerPositiveCaBranchV1AlphaContactAngleFvPatchScalarField::
dynamicKistlerPositiveCaBranchV1AlphaContactAngleFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    alphaContactAngleTwoPhaseFvPatchScalarField(p, iF, dict),
    thetaA_(readScalar(dict.lookup("thetaA"))),
    thetaR_(readScalar(dict.lookup("thetaR"))),
    theta0_
    (
        dict.found("thetaE")
      ? readScalar(dict.lookup("thetaE"))
      : dict.found("theta0")
      ? readScalar(dict.lookup("theta0"))
      : 0.5*(thetaA_ + thetaR_)
    ),
    mu_(readScalar(dict.lookup("mu"))),
    sigma_(readScalar(dict.lookup("sigma"))),
    uSmall_
    (
        dict.found("uSmall")
      ? readScalar(dict.lookup("uSmall"))
      : SMALL
    ),
    debugInfo_(dict.lookupOrDefault<Switch>("debugInfo", true)),
    debugInterval_(dict.lookupOrDefault<label>("debugInterval", 50)),
    lastDebugTimeIndex_(-1)
{
    if (sigma_ <= VSMALL)
    {
        FatalErrorInFunction
            << "sigma must be positive for dynamicKistlerPositiveCaBranchV1AlphaContactAngle"
            << exit(FatalError);
    }

    if (mu_ < 0)
    {
        FatalErrorInFunction
            << "mu must be non-negative for dynamicKistlerPositiveCaBranchV1AlphaContactAngle"
            << exit(FatalError);
    }

    if (debugInterval_ < 1)
    {
        debugInterval_ = 1;
    }

    evaluate();
}


dynamicKistlerPositiveCaBranchV1AlphaContactAngleFvPatchScalarField::
dynamicKistlerPositiveCaBranchV1AlphaContactAngleFvPatchScalarField
(
    const dynamicKistlerPositiveCaBranchV1AlphaContactAngleFvPatchScalarField& acpsf
)
:
    alphaContactAngleTwoPhaseFvPatchScalarField(acpsf),
    thetaA_(acpsf.thetaA_),
    thetaR_(acpsf.thetaR_),
    theta0_(acpsf.theta0_),
    mu_(acpsf.mu_),
    sigma_(acpsf.sigma_),
    uSmall_(acpsf.uSmall_),
    debugInfo_(acpsf.debugInfo_),
    debugInterval_(acpsf.debugInterval_),
    lastDebugTimeIndex_(-1)
{}


dynamicKistlerPositiveCaBranchV1AlphaContactAngleFvPatchScalarField::
dynamicKistlerPositiveCaBranchV1AlphaContactAngleFvPatchScalarField
(
    const dynamicKistlerPositiveCaBranchV1AlphaContactAngleFvPatchScalarField& acpsf,
    const DimensionedField<scalar, volMesh>& iF
)
:
    alphaContactAngleTwoPhaseFvPatchScalarField(acpsf, iF),
    thetaA_(acpsf.thetaA_),
    thetaR_(acpsf.thetaR_),
    theta0_(acpsf.theta0_),
    mu_(acpsf.mu_),
    sigma_(acpsf.sigma_),
    uSmall_(acpsf.uSmall_),
    debugInfo_(acpsf.debugInfo_),
    debugInterval_(acpsf.debugInterval_),
    lastDebugTimeIndex_(-1)
{}


// Hoffman function

scalar dynamicKistlerPositiveCaBranchV1AlphaContactAngleFvPatchScalarField::hoffmanFunction
(
    const scalar x
) const
{
    if (x <= 0)
    {
        return 0;
    }

    const scalar xx = x/(1.0 + 1.31*pow(x, 0.99));

    scalar c = 1.0 - 2.0*tanh(5.16*pow(xx, 0.706));
    c = min(scalar(1), max(scalar(-1), c));

    return acos(c);
}


scalar dynamicKistlerPositiveCaBranchV1AlphaContactAngleFvPatchScalarField::inverseHoffmanFunction
(
    const scalar thetaRad
) const
{
    if (thetaRad <= 0)
    {
        return 0;
    }

    scalar lo = 0;
    scalar hi = 65;

    while (hoffmanFunction(hi) < thetaRad && hi < 1e10)
    {
        hi *= 2;
    }

    for (label i=0; i<60; ++i)
    {
        const scalar mid = 0.5*(lo + hi);

        if (hoffmanFunction(mid) < thetaRad)
        {
            lo = mid;
        }
        else
        {
            hi = mid;
        }
    }

    return 0.5*(lo + hi);
}


// Main theta function

tmp<scalarField> dynamicKistlerPositiveCaBranchV1AlphaContactAngleFvPatchScalarField::theta
(
    const fvPatchVectorField& Up,
    const fvsPatchVectorField& nHat
) const
{
    const scalar degToRad = constant::mathematical::pi/180.0;
    const scalar radToDeg = 180.0/constant::mathematical::pi;

    const vectorField nf(patch().nf());

    // OpenFOAM-style contact-line speed proxy:
    // near-wall cell-centre velocity relative to wall velocity,
    // projected onto the wall-tangential plane.
    vectorField Uwall(Up.patchInternalField() - Up);
    Uwall -= (nf & Uwall)*nf;

    // Interface normal projected onto the wall.
    vectorField nWallRaw(nHat - (nf & nHat)*nf);

    // Used only for debug filtering of actual interface faces.
    tmp<scalarField> tMagNWallRaw = mag(nWallRaw);
    const scalarField& magNWallRaw = tMagNWallRaw();

    vectorField nWall(nWallRaw);
    nWall /= (mag(nWall) + SMALL);

    // Signed contact-line speed proxy.
    //
    // Current sign convention:
    //   uwall < -uSmall_: advancing branch
    //   uwall >  uSmall_: receding branch
    //
    // If bubble nose/tail are found to be swapped, reverse the two branch
    // conditions below.
    const scalarField uwall(nWall & Uwall);

    const scalar invA = inverseHoffmanFunction(thetaA_*degToRad);
    const scalar invR = inverseHoffmanFunction(thetaR_*degToRad);

    scalarField thetaDyn(size(), theta0_);
    scalarField CaField(size(), 0);

    forAll(uwall, facei)
    {
        if (uwall[facei] < -uSmall_)
        {
            const scalar Ca = mu_*mag(uwall[facei])/sigma_;
            CaField[facei] = Ca;

            // Advancing branch:
            // theta can exceed thetaA. No hard clamp to thetaA.
            thetaDyn[facei] =
                radToDeg*hoffmanFunction(invA + Ca);
        }
        else if (uwall[facei] > uSmall_)
        {
            const scalar Ca = mu_*mag(uwall[facei])/sigma_;
            CaField[facei] = Ca;

            // Receding branch, positive-|Ca| convention test:
            // theta is computed from thetaR with +|Ca|, no hard clamp.
            thetaDyn[facei] =
                radToDeg*hoffmanFunction(invR + Ca);
        }
        else
        {
            // No history variable is stored; near-static faces use theta0.
            thetaDyn[facei] = theta0_;
        }
    }

    // Debug: statistics only on actual interface faces.
    // This does NOT change the returned theta field.
    if (debugInfo_)
    {
        const Time& runTime = patch().boundaryMesh().mesh().time();
        const label timeIndex = runTime.timeIndex();

        if
        (
            timeIndex != lastDebugTimeIndex_
         && (timeIndex % debugInterval_ == 0)
        )
        {
            lastDebugTimeIndex_ = timeIndex;

            label nFacesAll = size();
            label nInterfaceAll = 0;
            label nAdvAll = 0;
            label nRecAll = 0;
            label nStaAll = 0;
            label nMovingAll = 0;

            scalar uwMin = GREAT;
            scalar uwMax = -GREAT;
            scalar uwAbsMax = 0;
            scalar uwSum = 0;

            scalar caMax = 0;
            scalar caSum = 0;

            scalar thetaMin = GREAT;
            scalar thetaMax = -GREAT;
            scalar thetaSum = 0;

            forAll(thetaDyn, facei)
            {
                const bool hasInterface = (magNWallRaw[facei] > 1e-3);

                if (!hasInterface)
                {
                    continue;
                }

                ++nInterfaceAll;

                if (uwall[facei] < -uSmall_)
                {
                    ++nAdvAll;
                }
                else if (uwall[facei] > uSmall_)
                {
                    ++nRecAll;
                }
                else
                {
                    ++nStaAll;
                }

                uwMin = min(uwMin, uwall[facei]);
                uwMax = max(uwMax, uwall[facei]);
                uwAbsMax = max(uwAbsMax, mag(uwall[facei]));
                uwSum += uwall[facei];

                thetaMin = min(thetaMin, thetaDyn[facei]);
                thetaMax = max(thetaMax, thetaDyn[facei]);
                thetaSum += thetaDyn[facei];

                if (CaField[facei] > 0)
                {
                    caMax = max(caMax, CaField[facei]);
                    caSum += CaField[facei];
                    ++nMovingAll;
                }
            }

            reduce(nFacesAll, sumOp<label>());
            reduce(nInterfaceAll, sumOp<label>());
            reduce(nAdvAll, sumOp<label>());
            reduce(nRecAll, sumOp<label>());
            reduce(nStaAll, sumOp<label>());
            reduce(nMovingAll, sumOp<label>());

            reduce(uwMin, minOp<scalar>());
            reduce(uwMax, maxOp<scalar>());
            reduce(uwAbsMax, maxOp<scalar>());
            reduce(uwSum, sumOp<scalar>());

            reduce(caMax, maxOp<scalar>());
            reduce(caSum, sumOp<scalar>());

            reduce(thetaMin, minOp<scalar>());
            reduce(thetaMax, maxOp<scalar>());
            reduce(thetaSum, sumOp<scalar>());

            if (Pstream::master())
            {
                if (nInterfaceAll > 0)
                {
                    const scalar uwMean = uwSum/scalar(nInterfaceAll);
                    const scalar thetaMean = thetaSum/scalar(nInterfaceAll);
                    const scalar caMean =
                        (nMovingAll > 0 ? caSum/scalar(nMovingAll) : scalar(0));

                    Info<< "dynamicKistlerPositiveCaBranchV1_newDCA"
                        << " time=" << runTime.value()
                        << " patch=" << patch().name()
                        << " faces=" << nFacesAll
                        << " interfaceFaces=" << nInterfaceAll
                        << " adv/rec/static(interface)="
                        << nAdvAll << "/" << nRecAll << "/" << nStaAll
                        << " uwall_interface[min/mean/max/absMax]="
                        << uwMin << "/" << uwMean << "/"
                        << uwMax << "/" << uwAbsMax
                        << " Ca_interface[mean/max]="
                        << caMean << "/" << caMax
                        << " thetaDyn_interface[min/mean/max]="
                        << thetaMin << "/" << thetaMean << "/" << thetaMax
                        << " anchors(thetaA/thetaR/theta0)="
                        << thetaA_ << "/" << thetaR_ << "/" << theta0_
                        << " convention=(Ca=mag(uwall), uwall<-uSmall:thetaA, uwall>uSmall:thetaR, nearZero:thetaE)"
                        << " unbounded=true noHardClamp=true"
                        << nl;
                }
                else
                {
                    Info<< "dynamicKistlerPositiveCaBranchV1_newDCA"
                        << " time=" << runTime.value()
                        << " patch=" << patch().name()
                        << " faces=" << nFacesAll
                        << " interfaceFaces=0"
                        << " anchors(thetaA/thetaR/theta0)="
                        << thetaA_ << "/" << thetaR_ << "/" << theta0_
                        << " convention=(Ca=mag(uwall), uwall<-uSmall:thetaA, uwall>uSmall:thetaR, nearZero:thetaE)"
                        << " unbounded=true noHardClamp=true"
                        << nl;
                }
            }
        }
    }

    return tmp<scalarField>(new scalarField(thetaDyn));
}


void dynamicKistlerPositiveCaBranchV1AlphaContactAngleFvPatchScalarField::write(Ostream& os) const
{
    alphaContactAngleTwoPhaseFvPatchScalarField::write(os);

    os.writeKeyword("thetaA") << thetaA_ << token::END_STATEMENT << nl;
    os.writeKeyword("thetaR") << thetaR_ << token::END_STATEMENT << nl;
    os.writeKeyword("thetaE") << theta0_ << token::END_STATEMENT << nl;
    os.writeKeyword("theta0") << theta0_ << token::END_STATEMENT << nl;
    os.writeKeyword("mu") << mu_ << token::END_STATEMENT << nl;
    os.writeKeyword("sigma") << sigma_ << token::END_STATEMENT << nl;
    os.writeKeyword("uSmall") << uSmall_ << token::END_STATEMENT << nl;
    os.writeKeyword("debugInfo") << debugInfo_ << token::END_STATEMENT << nl;
    os.writeKeyword("debugInterval") << debugInterval_ << token::END_STATEMENT << nl;

    this->writeEntry("value", os);
}


makePatchTypeField
(
    fvPatchScalarField,
    dynamicKistlerPositiveCaBranchV1AlphaContactAngleFvPatchScalarField
);

} // End namespace Foam

// ************************************************************************* //
