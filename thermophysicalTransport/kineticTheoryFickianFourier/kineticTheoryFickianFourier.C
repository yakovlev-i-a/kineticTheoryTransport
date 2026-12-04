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

#include "kineticTheoryFickianFourier.H"
#include "fvcDiv.H"
#include "fvcLaplacian.H"
#include "fvcSnGrad.H"
#include "fvmSup.H"
#include "surfaceInterpolate.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace laminarThermophysicalTransportModels
{

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

template<class laminarThermophysicalTransportModel>
void kineticTheoryFickianFourier<laminarThermophysicalTransportModel>::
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
kineticTheoryFickianFourier<laminarThermophysicalTransportModel>::Dm() const
{
    if (!Dm_.size())
    {
        updateDm();
    }

    return Dm_;
}


template<class laminarThermophysicalTransportModel>
void kineticTheoryFickianFourier<laminarThermophysicalTransportModel>::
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
kineticTheoryFickianFourier<laminarThermophysicalTransportModel>::DT() const
{
    if (!DT_.size())
    {
        updateDT();
    }

    return DT_;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class laminarThermophysicalTransportModel>
kineticTheoryFickianFourier<laminarThermophysicalTransportModel>::
kineticTheoryFickianFourier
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
bool kineticTheoryFickianFourier<laminarThermophysicalTransportModel>::read()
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
kineticTheoryFickianFourier<laminarThermophysicalTransportModel>::D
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
kineticTheoryFickianFourier<laminarThermophysicalTransportModel>::D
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
kineticTheoryFickianFourier<laminarThermophysicalTransportModel>::DEff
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
kineticTheoryFickianFourier<laminarThermophysicalTransportModel>::DEff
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
kineticTheoryFickianFourier<laminarThermophysicalTransportModel>::j
(
    const volScalarField& Yi
) const
{
    if (!thermalDiffusion_)
    {
        return unityLewisFourier
            <laminarThermophysicalTransportModel>::j(Yi);
    }

    const label i = this->thermo().specieIndex(Yi);
    const volScalarField& T = this->thermo().T();

    return
        unityLewisFourier<laminarThermophysicalTransportModel>::j(Yi)
      - fvc::interpolate(DT()[i])
       *fvc::snGrad(T)/fvc::interpolate(T);
}


template<class laminarThermophysicalTransportModel>
tmp<scalarField>
kineticTheoryFickianFourier<laminarThermophysicalTransportModel>::j
(
    const volScalarField& Yi,
    const label patchi
) const
{
    if (!thermalDiffusion_)
    {
        return unityLewisFourier
            <laminarThermophysicalTransportModel>::j(Yi, patchi);
    }

    const label i = this->thermo().specieIndex(Yi);
    const volScalarField& T = this->thermo().T();

    return
        unityLewisFourier<laminarThermophysicalTransportModel>::j(Yi, patchi)
      - DT()[i].boundaryField()[patchi]
       *T.boundaryField()[patchi].snGrad()
       /T.boundaryField()[patchi];
}


template<class laminarThermophysicalTransportModel>
tmp<fvScalarMatrix>
kineticTheoryFickianFourier<laminarThermophysicalTransportModel>::divj
(
    volScalarField& Yi
) const
{
    if (!thermalDiffusion_)
    {
        return unityLewisFourier
            <laminarThermophysicalTransportModel>::divj(Yi);
    }

    const label i = this->thermo().specieIndex(Yi);
    const volScalarField& T = this->thermo().T();

    return
        unityLewisFourier<laminarThermophysicalTransportModel>::divj(Yi)
      - fvc::div
        (
            fvc::interpolate(DT()[i])
           *fvc::snGrad(T)/fvc::interpolate(T)
           *T.mesh().magSf()
        );
}


template<class laminarThermophysicalTransportModel>
tmp<surfaceScalarField>
kineticTheoryFickianFourier<laminarThermophysicalTransportModel>::q() const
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
        surfaceScalarField sumJ
        (
            surfaceScalarField::New
            (
                "sumJ",
                Y[0].mesh(),
                dimensionedScalar(dimMass/dimArea/dimTime, 0)
            )
        );

        surfaceScalarField sumJh
        (
            surfaceScalarField::New
            (
                "sumJh",
                Y[0].mesh(),
                dimensionedScalar(sumJ.dimensions()*dimEnergy/dimMass, 0)
            )
        );

        forAll(Y, i)
        {
            if (i != this->thermo().defaultSpecie())
            {
                const volScalarField hi(this->thermo().hsi(i, p, T));

                const surfaceScalarField ji(this->j(Y[i]));

                sumJ += ji;

                sumJh += ji*fvc::interpolate(hi);
            }
        }

        {
            const label i = this->thermo().defaultSpecie();

            const volScalarField hi(this->thermo().hsi(i, p, T));

            sumJh -= sumJ*fvc::interpolate(hi);
        }

        tmpq.ref() += sumJh;
    }

    return tmpq;
}


template<class laminarThermophysicalTransportModel>
tmp<scalarField>
kineticTheoryFickianFourier<laminarThermophysicalTransportModel>::q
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
        scalarField sumJ(tmpq->size(), scalar(0));
        scalarField sumJh(tmpq->size(), scalar(0));

        forAll(Y, i)
        {
            if (i != this->thermo().defaultSpecie())
            {
                const scalarField hi(this->thermo().hsi(i, p, T));

                const scalarField ji(this->j(Y[i], patchi));

                sumJ += ji;

                sumJh += ji*hi;
            }
        }

        {
            const label i = this->thermo().defaultSpecie();

            const scalarField hi(this->thermo().hsi(i, p, T));

            sumJh -= sumJ*hi;
        }

        tmpq.ref() += sumJh;
    }

    return tmpq;
}


template<class laminarThermophysicalTransportModel>
tmp<fvScalarMatrix>
kineticTheoryFickianFourier<laminarThermophysicalTransportModel>::
divq(volScalarField& he) const
{
    tmp<fvScalarMatrix> tmpDivq
    (
        fvm::Su
        (
            -fvc::laplacian(this->alpha()*this->kappaEff(), this->thermo().T()),
            he
        )
    );

    const PtrList<volScalarField>& Y = this->thermo().Y();
    const volScalarField& p = this->thermo().p();
    const volScalarField& T = this->thermo().T();

    tmpDivq.ref() -=
        fvm::laplacianCorrection(this->alpha()*this->alphaEff(), he);

    surfaceScalarField sumJ
    (
        surfaceScalarField::New
        (
            "sumJ",
            he.mesh(),
            dimensionedScalar(dimMass/dimArea/dimTime, 0)
        )
    );

    surfaceScalarField sumJh
    (
        surfaceScalarField::New
        (
            "sumJh",
            he.mesh(),
            dimensionedScalar(sumJ.dimensions()*he.dimensions(), 0)
        )
    );

    forAll(Y, i)
    {
        if (i != this->thermo().defaultSpecie())
        {
            const volScalarField hi(this->thermo().hsi(i, p, T));

            const surfaceScalarField ji(this->j(Y[i]));

            sumJ += ji;

            sumJh += ji*fvc::interpolate(hi);
        }
    }

    {
        const label i = this->thermo().defaultSpecie();

        const volScalarField hi(this->thermo().hsi(i, p, T));

        sumJh -= sumJ*fvc::interpolate(hi);
    }

    tmpDivq.ref() += fvc::div(sumJh*he.mesh().magSf());

    return tmpDivq;
}


template<class laminarThermophysicalTransportModel>
void kineticTheoryFickianFourier<laminarThermophysicalTransportModel>::predict()
{
    unityLewisFourier<laminarThermophysicalTransportModel>::predict();
    updateDm();

    if (thermalDiffusion_)
    {
        updateDT();
    }
}


template<class laminarThermophysicalTransportModel>
bool kineticTheoryFickianFourier<laminarThermophysicalTransportModel>::movePoints()
{
    return true;
}


template<class laminarThermophysicalTransportModel>
void kineticTheoryFickianFourier<laminarThermophysicalTransportModel>::topoChange
(
    const polyTopoChangeMap& map
)
{
    Dm_.clear();
    DT_.clear();
}


template<class laminarThermophysicalTransportModel>
void kineticTheoryFickianFourier<laminarThermophysicalTransportModel>::mapMesh
(
    const polyMeshMap& map
)
{
    Dm_.clear();
    DT_.clear();
}


template<class laminarThermophysicalTransportModel>
void kineticTheoryFickianFourier<laminarThermophysicalTransportModel>::distribute
(
    const polyDistributionMap& map
)
{
    Dm_.clear();
    DT_.clear();
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace laminarThermophysicalTransportModels
} // End namespace Foam

// ************************************************************************* //
