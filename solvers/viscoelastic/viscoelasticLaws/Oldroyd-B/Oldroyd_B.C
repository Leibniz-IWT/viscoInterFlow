/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | foam-extend: Open Source CFD
   \\    /   O peration     | Version:     4.0
    \\  /    A nd           | Web:         http://www.foam-extend.org
     \\/     M anipulation  | For copyright notice see file Copyright
-------------------------------------------------------------------------------
License
    This file is part of foam-extend.

    foam-extend is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation, either version 3 of the License, or (at your
    option) any later version.

    foam-extend is distributed in the hope that it will be useful, but
    WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
    General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with foam-extend.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "Oldroyd_B.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(Oldroyd_B, 0);
    addToRunTimeSelectionTable(viscoelasticLaw, Oldroyd_B, dictionary);
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::Oldroyd_B::Oldroyd_B
(
    const word& name,
    const volVectorField& U,
    const surfaceScalarField& phi,
    const dictionary& dict
)
:
    viscoelasticLaw(name, U, phi),
    twoPhaseMixture(U.mesh(), dict),
    tau_
    (
        IOobject
        (
            "tau" + name,
            U.time().timeName(),
            U.mesh(),
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        U.mesh()
    ),
    etaS1_("etaS", dimDynamicViscosity, dict.subDict(phase1Name_ == "1" ? "phase1": phase1Name_)),
    etaS2_("etaS", dimDynamicViscosity, dict.subDict(phase2Name_ == "2" ? "phase2": phase2Name_)),
    etaP1_("etaP", dimDynamicViscosity, dict.subDict(phase1Name_ == "1" ? "phase1": phase1Name_)),
    etaP2_("etaP", dimDynamicViscosity, dict.subDict(phase2Name_ == "2" ? "phase2": phase2Name_)),
    lambda1_("lambda", dimTime, dict.subDict(phase1Name_ == "1" ? "phase1": phase1Name_)),
    lambda2_("lambda", dimTime, dict.subDict(phase2Name_ == "2" ? "phase2": phase2Name_))
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::tmp<Foam::fvVectorMatrix>
Foam::Oldroyd_B::divTau(volVectorField& U, volScalarField& alpha1, volScalarField& alpha2) const
{
    // Fixing Possible Non-Positive Values & Values Above 1
    volScalarField alpha1f = alpha1; //min(max(alpha1, scalar(0)), scalar(1));    
    volScalarField alpha2f = alpha2; //min(max(alpha2, scalar(0)), scalar(1)); 
    
    // Alpha Based Viscosities
	volScalarField etaPEff = alpha1f*etaP1_ + alpha2f*etaP2_;
	volScalarField etaSEff = alpha1f*etaS1_ + alpha2f*etaS2_;
    
    return
    (
        fvc::div(tau_, "div(tau)")
      + fvm::laplacian( (etaPEff + etaSEff), U, "laplacian(etaPEff+etaSEff,U)")
	  //+ ( fvc:: grad(U) & fvc:: grad(etaSEff) ) // Extra Damping Term
	  - fvc::laplacian(etaPEff, U, "laplacian(etaPEff,U)")
    );
}


void Foam::Oldroyd_B::correct(volScalarField& alpha1, volScalarField& alpha2)
{
    // Fixing Possible Non-Positive Values & Values Above 1
    volScalarField alpha1f = alpha1; //min(max(alpha1, scalar(0)), scalar(1));    
    volScalarField alpha2f = alpha2; //min(max(alpha2, scalar(0)), scalar(1)); 

    // Velocity gradient tensor
    const tmp<volTensorField> tL = fvc::grad(U());
    const volTensorField& L = tL();

    // Convected derivate term
    volTensorField C = tau_ & L;

    // Twice the rate of deformation tensor
    volSymmTensorField twoD = twoSymm(L);

	// Two phase mixture model parameters
	volScalarField lambda = alpha1f*lambda1_ + alpha2f*lambda2_;
	volScalarField etaP = alpha1f*etaP1_ + alpha2f*etaP2_;
    
    // Stress transport equation
    fvSymmTensorMatrix tauEqn
    (
        lambda*(fvm::ddt(tau_) + fvm::div(phi(), tau_))
     ==
        etaP*twoD
      + lambda*twoSymm(C)
      - fvm::Sp(1, tau_)
    );
	
	tauEqn.relax();
	tauEqn.solve();
}

// ************************************************************************* //
