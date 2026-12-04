/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2024-2025 LZF / kineticTheoryTransport
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of a derivative work of OpenFOAM (GPLv3).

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

#include "kineticTheoryHirschfelderCurtiss.H"
#include "fvcDiv.H"
#include "fvcGrad.H"
#include "fvcLaplacian.H"
#include "fvcSnGrad.H"
#include "fvmDiv.H"
#include "fvmLaplacian.H"
#include "fvmSup.H"
#include "surfaceInterpolate.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace laminarThermophysicalTransportModels
{

// * * * * * * * * * * * * * * * * Private Member Functions  * * * * * * * * //

template<class laminarThermophysicalTransportModel>
void kineticTheoryHirschfelderCurtiss<laminarThermophysicalTransportModel>::
updateDm() const
{
    const PtrList<volScalarField>& Y = this->thermo().Y();
    const volScalarField& p = this->thermo().p();
    const volScalarField& T = this->thermo().T();

    const kineticTheoryMixture& mixture =
        dynamicCast<const kineticTheoryMixture>(this->thermo());

    Dm_.setSize(Y.size());

    const volScalarField Wm(this->thermo().W());

    // sumXbyD 必须通过 volScalarField 运算累积（而非只改 primitiveFieldRef），
    // 否则 boundaryField 保持 0，导致 Dm 在边界除以 small -> 巨大值 -> 矩阵病态。
    volScalarField sumXbyD
    (
        volScalarField::New
        (
            "sumXbyD",
            T.mesh(),
            dimensionedScalar
            (
                dimless/dimKinematicViscosity/Wm.dimensions(),
                0
            )
        )
    );

    forAll(Dm_, i)
    {
        sumXbyD = dimensionedScalar(sumXbyD.dimensions(), 0);

        forAll(Y, j)
        {
            if (j != i)
            {
                // Dij 构造为完整 volScalarField（internal + boundary）
                volScalarField Dij
                (
                    volScalarField::New
                    (
                        "Dij",
                        T.mesh(),
                        dimensionedScalar(dimKinematicViscosity, 0)
                    )
                );

                forAll(T, celli)
                {
                    Dij[celli] =
                        mixture.Djk(i, j, p[celli], T[celli]);
                }
                forAll(T.boundaryField(), patchi)
                {
                    scalarField& bf = Dij.boundaryFieldRef()[patchi];
                    forAll(bf, facei)
                    {
                        bf[facei] = mixture.Djk
                        (
                            i, j,
                            p.boundaryField()[patchi][facei],
                            T.boundaryField()[patchi][facei]
                        );
                    }
                }

                sumXbyD += Y[j]/(this->thermo().Wi(j)*Dij);
            }
        }

        Dm_.set
        (
            i,
            (1 - Y[i])/Wm
           /max(sumXbyD, dimensionedScalar(sumXbyD.dimensions(), small))
        );

        // Предел чистого вида: при Y[i] -> 1 числитель (1 - Y[i]) и
        // знаменатель sum_{j!=i} Xj/Dij одновременно стремятся к нулю,
        // уравнение (21) становится неопределённым, а Dm обращается в 0.
        // В этом пределе берём коэффициент самодиффузии D_ii (как в
        // реализации авторов).
        const scalar pureTol = 1 - 1e-6;

        scalarField& Dmi = Dm_[i].primitiveFieldRef();
        const scalarField& Yi = Y[i].primitiveField();
        forAll(Dmi, celli)
        {
            if (Yi[celli] > pureTol)
            {
                Dmi[celli] = mixture.Djk(i, i, p[celli], T[celli]);
            }
        }

        forAll(Y[i].boundaryField(), patchi)
        {
            scalarField& Dmb = Dm_[i].boundaryFieldRef()[patchi];
            const scalarField& Yb = Y[i].boundaryField()[patchi];
            const scalarField& pb = p.boundaryField()[patchi];
            const scalarField& Tb = T.boundaryField()[patchi];

            forAll(Dmb, facei)
            {
                if (Yb[facei] > pureTol)
                {
                    Dmb[facei] = mixture.Djk(i, i, pb[facei], Tb[facei]);
                }
            }
        }
    }
}


template<class laminarThermophysicalTransportModel>
const PtrList<volScalarField>&
kineticTheoryHirschfelderCurtiss<laminarThermophysicalTransportModel>::Dm() const
{
    if (!Dm_.size())
    {
        updateDm();
    }

    return Dm_;
}


template<class laminarThermophysicalTransportModel>
void kineticTheoryHirschfelderCurtiss<laminarThermophysicalTransportModel>::
updateVc() const
{
    const PtrList<volScalarField>& Y = this->thermo().Y();
    const volScalarField& rho = this->momentumTransport().rho();
    const volScalarField Wm(this->thermo().W());
    const fvMesh& mesh = rho.mesh();

    if (!phiVcPtr_.valid())
    {
        phiVcPtr_.reset
        (
            surfaceScalarField::New
            (
                "phiVc",
                mesh,
                dimensionedScalar(dimMass/dimTime, 0)
            ).ptr()
        );
    }

    volVectorField Vc
    (
        volVectorField::New
        (
            "Vc",
            mesh,
            dimensionedVector(dimVelocity, Zero)
        )
    );

    const PtrList<volScalarField>& Dmi = this->Dm();

    forAll(Y, k)
    {
        Vc += Dmi[k]*fvc::grad(Y[k]) + (Dmi[k]*Y[k]/Wm)*fvc::grad(Wm);
    }

    phiVcPtr_() = fvc::interpolate(rho*Vc) & mesh.Sf();
}


template<class laminarThermophysicalTransportModel>
const surfaceScalarField&
kineticTheoryHirschfelderCurtiss<laminarThermophysicalTransportModel>::
phiVc() const
{
    if (!phiVcPtr_.valid())
    {
        updateVc();
    }

    return phiVcPtr_();
}


template<class laminarThermophysicalTransportModel>
void kineticTheoryHirschfelderCurtiss<laminarThermophysicalTransportModel>::
updateDT() const
{
    const PtrList<volScalarField>& Y = this->thermo().Y();
    const volScalarField& p = this->thermo().p();
    const volScalarField& T = this->thermo().T();

    const kineticTheoryMixture& mixture =
        dynamicCast<const kineticTheoryMixture>(this->thermo());

    const label nsp = Y.size();

    // One L-matrix solve per cell/face gives every species' coefficient at
    // once; solving per species would repeat the same system nsp times
    if (DT_.size() != nsp)
    {
        DT_.setSize(nsp);

        forAll(Y, i)
        {
            DT_.set
            (
                i,
                new volScalarField
                (
                    IOobject
                    (
                        "DT_" + Y[i].name(),
                        T.mesh().time().name(),
                        T.mesh(),
                        IOobject::NO_READ,
                        IOobject::NO_WRITE,
                        false
                    ),
                    T.mesh(),
                    dimensionedScalar(dimDynamicViscosity, 0.0)
                )
            );
        }
    }

    scalarField y(nsp);
    scalarField dt(nsp);

    forAll(T, celli)
    {
        forAll(Y, j)
        {
            y[j] = Y[j][celli];
        }

        mixture.DTi(dt, y, p[celli], T[celli]);

        forAll(Y, i)
        {
            DT_[i].primitiveFieldRef()[celli] = dt[i];
        }
    }

    forAll(T.boundaryField(), patchi)
    {
        const scalarField& pf = p.boundaryField()[patchi];
        const scalarField& Tf = T.boundaryField()[patchi];

        forAll(Tf, facei)
        {
            forAll(Y, j)
            {
                y[j] = Y[j].boundaryField()[patchi][facei];
            }

            mixture.DTi(dt, y, pf[facei], Tf[facei]);

            forAll(Y, i)
            {
                DT_[i].boundaryFieldRef()[patchi][facei] = dt[i];
            }
        }
    }
}



template<class laminarThermophysicalTransportModel>
const PtrList<volScalarField>&
kineticTheoryHirschfelderCurtiss<laminarThermophysicalTransportModel>::DT() const
{
    if (!DT_.size())
    {
        updateDT();
    }

    return DT_;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class laminarThermophysicalTransportModel>
kineticTheoryHirschfelderCurtiss<laminarThermophysicalTransportModel>::
kineticTheoryHirschfelderCurtiss
(
    const momentumTransportModel& momentumTransport,
    const thermoModel& thermo
)
:
    unityLewisFourier<laminarThermophysicalTransportModel>
    (
        typeName,
        momentumTransport,
        thermo
    ),
    thermalDiffusion_(false)
{
    read();
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class laminarThermophysicalTransportModel>
bool kineticTheoryHirschfelderCurtiss<laminarThermophysicalTransportModel>::
read()
{
    const bool ok =
        unityLewisFourier<laminarThermophysicalTransportModel>::read();

    thermalDiffusion_ =
        this->typeDict().template lookupOrDefault<Switch>
        (
            "thermalDiffusion",
            false
        );

    DT_.clear();

    return ok;
}


template<class laminarThermophysicalTransportModel>
tmp<volScalarField>
kineticTheoryHirschfelderCurtiss<laminarThermophysicalTransportModel>::D
(
    const volScalarField& Yi
) const
{
    return volScalarField::New
    (
        "D",
        this->momentumTransport().rho()
       *Dm()[this->thermo().specieIndex(Yi)]
    );
}


template<class laminarThermophysicalTransportModel>
tmp<scalarField>
kineticTheoryHirschfelderCurtiss<laminarThermophysicalTransportModel>::D
(
    const volScalarField& Yi,
    const label patchi
) const
{
    return
        this->momentumTransport().rho().boundaryField()[patchi]
       *Dm()[this->thermo().specieIndex(Yi)].boundaryField()[patchi];
}


template<class laminarThermophysicalTransportModel>
tmp<volScalarField>
kineticTheoryHirschfelderCurtiss<laminarThermophysicalTransportModel>::DEff
(
    const volScalarField& Yi
) const
{
    return volScalarField::New
    (
        "DEff",
        this->momentumTransport().rho()
       *Dm()[this->thermo().specieIndex(Yi)]
    );
}


template<class laminarThermophysicalTransportModel>
tmp<scalarField>
kineticTheoryHirschfelderCurtiss<laminarThermophysicalTransportModel>::DEff
(
    const volScalarField& Yi,
    const label patchi
) const
{
    return
        this->momentumTransport().rho().boundaryField()[patchi]
       *Dm()[this->thermo().specieIndex(Yi)].boundaryField()[patchi];
}


template<class laminarThermophysicalTransportModel>
tmp<surfaceScalarField>
kineticTheoryHirschfelderCurtiss<laminarThermophysicalTransportModel>::j
(
    const volScalarField& Yi
) const
{
    const label i = this->thermo().specieIndex(Yi);
    const volScalarField& rho = this->momentumTransport().rho();
    const volScalarField Wm(this->thermo().W());
    const volScalarField& Di = Dm()[i];

    tmp<surfaceScalarField> tj
    (
        surfaceScalarField::New
        (
            IOobject::groupName
            (
                "j(" + Yi.name() + ')',
                this->thermo().phaseName()
            ),
           -fvc::interpolate(rho*Di)*fvc::snGrad(Yi)
           -fvc::interpolate(rho*Di*Yi/Wm)*fvc::snGrad(Wm)
          + (phiVc()/rho.mesh().magSf())*fvc::interpolate(Yi)
        )
    );

    if (thermalDiffusion_)
    {
        const volScalarField& T = this->thermo().T();

        tj.ref() -=
            fvc::interpolate(DT()[i])
           *fvc::snGrad(T)/fvc::interpolate(T);
    }

    return tj;
}


template<class laminarThermophysicalTransportModel>
tmp<scalarField>
kineticTheoryHirschfelderCurtiss<laminarThermophysicalTransportModel>::j
(
    const volScalarField& Yi,
    const label patchi
) const
{
    const label i = this->thermo().specieIndex(Yi);
    const scalarField& rhop =
        this->momentumTransport().rho().boundaryField()[patchi];
    const volScalarField Wm(this->thermo().W());
    const scalarField Wmp = Wm.boundaryField()[patchi];
    const scalarField snGradWmp = Wm.boundaryField()[patchi].snGrad();
    const scalarField& Dip = Dm()[i].boundaryField()[patchi];
    const fvMesh& mesh = Yi.mesh();

    tmp<scalarField> tj
    (
      - rhop*Dip*Yi.boundaryField()[patchi].snGrad()
      - rhop*Dip*Yi.boundaryField()[patchi]/Wmp*snGradWmp
      + (
            phiVc().boundaryField()[patchi]
           /mesh.magSf().boundaryField()[patchi]
        )*Yi.boundaryField()[patchi]
    );

    if (thermalDiffusion_)
    {
        const volScalarField& T = this->thermo().T();

        tj.ref() -=
            DT()[i].boundaryField()[patchi]
           *T.boundaryField()[patchi].snGrad()
           /T.boundaryField()[patchi];
    }

    return tj;
}


template<class laminarThermophysicalTransportModel>
tmp<fvScalarMatrix>
kineticTheoryHirschfelderCurtiss<laminarThermophysicalTransportModel>::divj
(
    volScalarField& Yi
) const
{
    const label i = this->thermo().specieIndex(Yi);
    const volScalarField& rho = this->momentumTransport().rho();
    const volScalarField Wm(this->thermo().W());
    const volScalarField& Di = Dm()[i];

    tmp<fvScalarMatrix> tDivj
    (
        - fvm::laplacian(rho*Di, Yi)
        - fvc::laplacian(rho*Di*Yi/Wm, Wm)
    );

    tDivj.ref() += fvm::div(phiVc(), Yi, "div(phi,Yi_h)");

    if (thermalDiffusion_)
    {
        const volScalarField& T = this->thermo().T();

        tDivj.ref() -= fvc::div
        (
            fvc::interpolate(DT()[i])
           *fvc::snGrad(T)/fvc::interpolate(T)
           *T.mesh().magSf()
        );
    }

    return tDivj;
}


template<class laminarThermophysicalTransportModel>
tmp<surfaceScalarField>
kineticTheoryHirschfelderCurtiss<laminarThermophysicalTransportModel>::q() const
{
    tmp<surfaceScalarField> tmpq
    (
        surfaceScalarField::New
        (
            IOobject::groupName
            (
                "q",
                this->thermo().phaseName()
            ),
           -fvc::interpolate(this->alpha()*this->kappaEff())
           *fvc::snGrad(this->thermo().T())
        )
    );

    const PtrList<volScalarField>& Y = this->thermo().Y();
    const volScalarField& p = this->thermo().p();
    const volScalarField& T = this->thermo().T();

    if (Y.size())
    {
        surfaceScalarField sumJh
        (
            surfaceScalarField::New
            (
                "sumJh",
                Y[0].mesh(),
                dimensionedScalar(dimEnergy/dimArea/dimTime, 0)
            )
        );

        forAll(Y, i)
        {
            const volScalarField hi(this->thermo().hsi(i, p, T));

            sumJh += j(Y[i])*fvc::interpolate(hi);
        }

        tmpq.ref() += sumJh;
    }

    return tmpq;
}


template<class laminarThermophysicalTransportModel>
tmp<scalarField>
kineticTheoryHirschfelderCurtiss<laminarThermophysicalTransportModel>::q
(
    const label patchi
) const
{
    tmp<scalarField> tmpq
    (
      - (
            this->alpha().boundaryField()[patchi]
           *this->kappaEff(patchi)
           *this->thermo().T().boundaryField()[patchi].snGrad()
        )
    );

    const PtrList<volScalarField>& Y = this->thermo().Y();
    const scalarField& p = this->thermo().p().boundaryField()[patchi];
    const scalarField& T = this->thermo().T().boundaryField()[patchi];

    if (Y.size())
    {
        scalarField sumJh(tmpq->size(), scalar(0));

        forAll(Y, i)
        {
            const scalarField hi(this->thermo().hsi(i, p, T));

            sumJh += j(Y[i], patchi)*hi;
        }

        tmpq.ref() += sumJh;
    }

    return tmpq;
}


template<class laminarThermophysicalTransportModel>
tmp<fvScalarMatrix>
kineticTheoryHirschfelderCurtiss<laminarThermophysicalTransportModel>::divq
(
    volScalarField& he
) const
{
    tmp<fvScalarMatrix> tmpDivq
    (
        fvm::Su
        (
            -fvc::laplacian(this->alpha()*this->kappaEff(), this->thermo().T()),
            he
        )
    );

    tmpDivq.ref() -=
        fvm::laplacianCorrection(this->alpha()*this->alphaEff(), he);

    const PtrList<volScalarField>& Y = this->thermo().Y();
    const volScalarField& p = this->thermo().p();
    const volScalarField& T = this->thermo().T();

    surfaceScalarField sumJh
    (
        surfaceScalarField::New
        (
            "sumJh",
            he.mesh(),
            dimensionedScalar(dimEnergy/dimArea/dimTime, 0)
        )
    );

    forAll(Y, i)
    {
        const volScalarField hi(this->thermo().hsi(i, p, T));

        sumJh += j(Y[i])*fvc::interpolate(hi);
    }

    tmpDivq.ref() += fvc::div(sumJh*he.mesh().magSf());

    return tmpDivq;
}


template<class laminarThermophysicalTransportModel>
void kineticTheoryHirschfelderCurtiss<laminarThermophysicalTransportModel>::
predict()
{
    unityLewisFourier<laminarThermophysicalTransportModel>::predict();
    updateDm();
    updateVc();

    if (thermalDiffusion_)
    {
        updateDT();
    }
}


template<class laminarThermophysicalTransportModel>
bool kineticTheoryHirschfelderCurtiss<laminarThermophysicalTransportModel>::
movePoints()
{
    return true;
}


template<class laminarThermophysicalTransportModel>
void kineticTheoryHirschfelderCurtiss<laminarThermophysicalTransportModel>::
topoChange
(
    const polyTopoChangeMap& map
)
{
    Dm_.clear();
    phiVcPtr_.clear();
    DT_.clear();
}


template<class laminarThermophysicalTransportModel>
void kineticTheoryHirschfelderCurtiss<laminarThermophysicalTransportModel>::
mapMesh
(
    const polyMeshMap& map
)
{
    Dm_.clear();
    phiVcPtr_.clear();
    DT_.clear();
}


template<class laminarThermophysicalTransportModel>
void kineticTheoryHirschfelderCurtiss<laminarThermophysicalTransportModel>::
distribute
(
    const polyDistributionMap& map
)
{
    Dm_.clear();
    phiVcPtr_.clear();
    DT_.clear();
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace laminarThermophysicalTransportModels
} // End namespace Foam

// ************************************************************************* //
