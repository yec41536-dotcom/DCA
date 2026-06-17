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

#ifndef dynamicKistlerAlphaContactAngleFvPatchScalarField_H
#define dynamicKistlerAlphaContactAngleFvPatchScalarField_H

#include "alphaContactAngleTwoPhaseFvPatchScalarField.H"
#include "fvPatchFields.H"
#include "fvPatchFieldMapper.H"
#include "surfaceFields.H"

namespace Foam
{

class dynamicKistlerAlphaContactAngleFvPatchScalarField
:
    public alphaContactAngleTwoPhaseFvPatchScalarField
{
    // Private data

        //- Advancing contact angle anchor [deg]
        scalar thetaA_;

        //- Receding contact angle anchor [deg]
        scalar thetaR_;

        //- Contact angle used only in the near-static dead-band [deg]
        scalar theta0_;

        //- Liquid dynamic viscosity used in Ca = mu*Ucl/sigma [Pa s]
        scalar mu_;

        //- Surface tension used in Ca = mu*Ucl/sigma [N/m]
        scalar sigma_;

        //- Velocity threshold for the near-static branch [m/s]
        scalar uSmall_;

        //- Print runtime statistics for theta/Ca/uwall
        Switch debugInfo_;

        //- Print debug info every N time indices
        label debugInterval_;

        //- Last time index already printed, to avoid repeated prints
        mutable label lastDebugTimeIndex_;


    // Private Member Functions

        //- Hoffman empirical function, angle returned in radians
        scalar hoffmanFunction(const scalar x) const;

        //- Numerical inverse of Hoffman empirical function
        scalar inverseHoffmanFunction(const scalar thetaRad) const;


public:

    //- Runtime type information
    TypeName("dynamicKistlerAlphaContactAngle");


    // Constructors

        dynamicKistlerAlphaContactAngleFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&
        );

        dynamicKistlerAlphaContactAngleFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const dictionary&
        );

        dynamicKistlerAlphaContactAngleFvPatchScalarField
        (
            const dynamicKistlerAlphaContactAngleFvPatchScalarField&,
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const fvPatchFieldMapper&
        );

        dynamicKistlerAlphaContactAngleFvPatchScalarField
        (
            const dynamicKistlerAlphaContactAngleFvPatchScalarField&
        );

        dynamicKistlerAlphaContactAngleFvPatchScalarField
        (
            const dynamicKistlerAlphaContactAngleFvPatchScalarField&,
            const DimensionedField<scalar, volMesh>&
        );

        virtual tmp<fvPatchScalarField> clone() const
        {
            return tmp<fvPatchScalarField>
            (
                new dynamicKistlerAlphaContactAngleFvPatchScalarField(*this)
            );
        }

        virtual tmp<fvPatchScalarField> clone
        (
            const DimensionedField<scalar, volMesh>& iF
        ) const
        {
            return tmp<fvPatchScalarField>
            (
                new dynamicKistlerAlphaContactAngleFvPatchScalarField(*this, iF)
            );
        }


    // Member Functions

        //- Evaluate and return the dynamic wall contact angle [deg]
        virtual tmp<scalarField> theta
        (
            const fvPatchVectorField& Up,
            const fvsPatchVectorField& nHat
        ) const;

        //- Write
        virtual void write(Ostream&) const;
};

} // End namespace Foam

#endif

// ************************************************************************* //
