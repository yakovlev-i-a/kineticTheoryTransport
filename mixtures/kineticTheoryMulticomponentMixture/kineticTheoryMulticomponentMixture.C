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

#include "kineticTheoryMulticomponentMixture.H"
#include "scalarMatrices.H"
#include "MMCollisionIntegralTables.H"

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

template<class ThermoType>
void
Foam::kineticTheoryMulticomponentMixture<ThermoType>::transportMixtureType::
WilkeWeights
(
    scalar p,
    scalar T
) const
{
    forAll(mu_, i)
    {
        mu_[i] = specieThermos_[i].mu(p, T);
    }

    forAll(M_, i)
    {
        scalar sumXphi = 0;

        forAll(M_, j)
        {
            if (i != j)
            {
                const scalar phiij =
                    sqr(1 + sqrt((mu_[i]/mu_[j])*B_(i, j)))/A_(i, j);

                sumXphi += X_[j]*phiij;
            }
            else
            {
                sumXphi += X_[j];
            }
        }

        w_[i] = X_[i]/sumXphi;
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class ThermoType>
Foam::kineticTheoryMulticomponentMixture<ThermoType>::
kineticTheoryMulticomponentMixture
(
    const dictionary& dict
)
:
    multicomponentMixture<ThermoType>(dict),
    mixture_("mixture", this->specieThermos()[0]),
    transportMixture_(this->specieThermos())
{}


template<class ThermoType>
Foam::kineticTheoryMulticomponentMixture<ThermoType>::transportMixtureType::
transportMixtureType
(
    const PtrList<ThermoType>& specieThermos
)
:
    specieThermos_(specieThermos),
    M_(specieThermos.size()),
    A_(specieThermos.size()),
    B_(specieThermos.size()),
    X_(specieThermos.size()),
    mu_(specieThermos.size()),
    w_(specieThermos.size())
{
    forAll(specieThermos_, i)
    {
        M_[i] = specieThermos[i].W();
    }

    forAll(M_, i)
    {
        forAll(M_, j)
        {
            if (i != j)
            {
                A_(i, j) = ((4/sqrt(2.0))*sqrt(1 + M_[i]/M_[j]));
                B_(i, j) = sqrt(M_[j]/M_[i]);
            }
        }
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class ThermoType>
Foam::scalar
Foam::kineticTheoryMulticomponentMixture<ThermoType>::transportMixtureType::
mu
(
    scalar p,
    scalar T
) const
{
    WilkeWeights(p, T);

    scalar mu = 0;
    forAll(w_, i)
    {
        mu += w_[i]*mu_[i];
    }

    return mu;
}


template<class ThermoType>
Foam::scalar
Foam::kineticTheoryMulticomponentMixture<ThermoType>::transportMixtureType::
kappa
(
    scalar p,
    scalar T
) const
{
    // Combination averaging (Mathur et al., Kee Eq. 12.119)
    scalar sum1 = 0;
    scalar sum2 = 0;

    forAll(X_, i)
    {
        const scalar kappai = specieThermos_[i].kappa(p, T);

        sum1 += X_[i]*kappai;
        sum2 += X_[i]/kappai;
    }

    return 0.5*(sum1 + 1/max(sum2, small));
}


template<class ThermoType>
const typename
Foam::kineticTheoryMulticomponentMixture<ThermoType>::thermoMixtureType&
Foam::kineticTheoryMulticomponentMixture<ThermoType>::thermoMixture
(
    const scalarFieldListSlice& Y
) const
{
    mixture_ = Y[0]*this->specieThermos()[0];

    for (label i=1; i<Y.size(); i++)
    {
        mixture_ += Y[i]*this->specieThermos()[i];
    }

    return mixture_;
}


template<class ThermoType>
const typename
Foam::kineticTheoryMulticomponentMixture<ThermoType>::transportMixtureType&
Foam::kineticTheoryMulticomponentMixture<ThermoType>::transportMixture
(
    const scalarFieldListSlice& Y
) const
{
    scalar sumX = 0;

    forAll(Y, i)
    {
        transportMixture_.X_[i] = Y[i]/this->specieThermos()[i].W();
        sumX += transportMixture_.X_[i];
    }

    forAll(Y, i)
    {
        transportMixture_.X_[i] /= sumX;
    }

    return transportMixture_;
}


template<class ThermoType>
const typename
Foam::kineticTheoryMulticomponentMixture<ThermoType>::transportMixtureType&
Foam::kineticTheoryMulticomponentMixture<ThermoType>::transportMixture
(
    const scalarFieldListSlice& Y,
    const thermoMixtureType&
) const
{
    transportMixture(Y);
    return transportMixture_;
}


template<class ThermoType>
void Foam::kineticTheoryMulticomponentMixture<ThermoType>::pairParams
(
    const label k,
    const label j,
    scalar& epsilonkj,
    scalar& sigmakj,
    scalar& deltastar
) const
{
    const scalar epsilonk = kB*this->specieThermo(k).welldepth(); // [J]
    const scalar epsilonj = kB*this->specieThermo(j).welldepth(); // [J]

    // Kee Eq. (12.36) - geometric-mean well depth
    epsilonkj = sqrt(epsilonk*epsilonj);

    const scalar sigmak = 1.0e-10*this->specieThermo(k).diameter(); // [m]
    const scalar sigmaj = 1.0e-10*this->specieThermo(j).diameter(); // [m]

    // Kee Eq. (12.35) - arithmetic-mean collision diameter
    sigmakj = 0.5*(sigmak + sigmaj);

    const scalar miuk =
        1.0e-21*pow(10, -7.0/2.0)*this->specieThermo(k).dipole();
    const scalar miuj =
        1.0e-21*pow(10, -7.0/2.0)*this->specieThermo(j).dipole();

    const scalar polark = 1.0e-30*this->specieThermo(k).polar();  // [m^3]
    const scalar polarj = 1.0e-30*this->specieThermo(j).polar();  // [m^3]

    deltastar = 0.0;

    // Stockmayer polar/nonpolar interaction corrections (Kee Eqs. 12.37-12.42)
    // Ported 1:1 from the validated of-11 standardKinetic reference.
    if (polark == 0.0)
    {
        if (polarj == 0.0)
        {
            // both species without polarizability correction
            deltastar =
                0.5*miuk*miuj/(epsilonkj*pow3(sigmakj));
        }
        else
        {
            const scalar alphajstar = polarj/pow3(sigmaj);     // non-polar
            const scalar miukstar =
                miuk/sqrt(epsilonk*pow3(sigmak));             // polar
            const scalar ksi =
                1.0 + 0.25*alphajstar*miukstar*sqrt(epsilonk/epsilonj);

            epsilonkj *= sqr(ksi);                            // Kee Eq. (12.38)
            sigmakj *= pow(ksi, -1.0/6.0);                    // Kee Eq. (12.39)

            deltastar =
                0.5*miuk*miuj/(epsilonkj*pow3(sigmakj));
        }
    }
    else
    {
        if (polarj == 0.0)
        {
            const scalar alphakstar = polark/pow3(sigmak);     // non-polar
            const scalar miujstar =
                miuj/sqrt(epsilonj*pow3(sigmaj));             // polar
            const scalar ksi =
                1.0 + 0.25*alphakstar*miujstar*sqrt(epsilonj/epsilonk);

            epsilonkj *= sqr(ksi);                            // Kee Eq. (12.38)
            sigmakj *= pow(ksi, -1.0/6.0);                    // Kee Eq. (12.39)

            deltastar =
                0.5*miuk*miuj/(epsilonkj*pow3(sigmakj));
        }
        else
        {
            deltastar = 0.0;
        }
    }
}


template<class ThermoType>
Foam::scalar
Foam::kineticTheoryMulticomponentMixture<ThermoType>::Djk
(
    const label k,
    const label j,
    const scalar p,
    const scalar T
) const
{
    const scalar Wk = this->specieThermo(k).W();   // [kg/kmol]
    const scalar Wj = this->specieThermo(j).W();   // [kg/kmol]

    // Защита от отрицательных/нулевых значений (резкие градиенты пламени)
    // могут привести к NaN/Inf в интеграле столкновений.
    const scalar pSafe = max(p, 1.0);      // [Pa]
    const scalar TSafe = max(T, 1.0);      // [K]

    // Reduced molecular weight, Kee Eq. (12.92)
    const scalar Wkj = Wk*Wj/(Wk + Wj);

    scalar epsilonkj, sigmakj, deltastar;
    pairParams(k, j, epsilonkj, sigmakj, deltastar);

    // Kee Eq. (12.8) - reduced temperature
    const scalar Tstar = max(TSafe*kB/epsilonkj, 1.0e-3);

    // Kee Table 12.1 - Omega^(1,1)* coefficients a_m
    const scalar a[6] = {1.0548, 0.15504, 0.55909, 2.1705, 0.093193, 1.5};

    // Kee Eq. (12.19) = (12.6)
    scalar omega =
        a[0]*pow(Tstar, -a[1]) + pow(Tstar + a[2], -a[3]);
    const scalar f =
        1.0
      + (exp(a[4]/Tstar) - exp(-a[5]/Tstar))*sqr(deltastar)
       /(2.0 + 2.5*deltastar);

    omega = max(omega*f, 1.0e-10);

    // Kee Eq. (12.113) - binary diffusion coefficient
    return
        max
        (
            3.0/16.0
           *sqrt(2.0*NA*pow3(kB*TSafe)/(PI*Wkj/1000.0))
           /(pSafe*sqr(sigmakj)*omega),
            1.0e-30
        );
}


template<class ThermoType>
void Foam::kineticTheoryMulticomponentMixture<ThermoType>::DTi
(
    scalarField& dt,
    const scalarField& y,
    const scalar p,
    const scalar T
) const
{
    const label nsp = y.size();

    dt.setSize(nsp);
    dt = 0;

    if (nsp < 2)
    {
        return;
    }

    const scalar pSafe = max(p, 1.0);      // [Pa]
    const scalar TSafe = max(T, 1.0);      // [K]
    // W() is [kg/kmol], so the molar gas constant is 1000*NA*kB
    // [J/(kmol K)] (NA is per mol, hence the 1000)
    const scalar Ru = 1000.0*NA*kB;        // [J/(kmol K)]

    // Mass fractions (y) -> mole fractions (x)
    scalarField W(nsp, 0.0);
    scalarField x(nsp, 0.0);
    scalar sumYbyW = 0;

    forAll(y, i)
    {
        W[i] = this->specieThermo(i).W();  // [kg/kmol]
        sumYbyW += y[i]/W[i];
    }

    forAll(y, i)
    {
        x[i] = y[i]/W[i]/max(sumYbyW, small);
    }

    // Species with a (numerically) zero mole fraction take no part in the
    // thermal diffusion and would leave whole zero rows in the L matrix
    // (a fresh CH4/air state has only a few species present). Solve the
    // reduced system over the present species only.
    labelList act(nsp);
    label n = 0;

    forAll(y, k)
    {
        if (x[k] > 1.0e-12)
        {
            act[n++] = k;
        }
    }

    act.setSize(n);

    // A single-species gas has no thermal diffusion
    if (n < 2)
    {
        return;
    }

    // Per-species data required by the Dixon-Lewis system
    scalarField xc(n, 0.0);
    scalarField Wc(n, 0.0);
    scalarField muc(n, 0.0);
    scalarField crotc(n, 0.0);
    scalarField rotc(n, 1.0);
    scalarField cinc(n, 0.0);

    for (label ii = 0; ii < n; ++ii)
    {
        const ThermoType& spec = this->specieThermo(act[ii]);

        xc[ii] = x[act[ii]];
        Wc[ii] = W[act[ii]];
        muc[ii] = spec.mu(pSafe, TSafe);
        cinc[ii] = spec.Cp(pSafe, TSafe)*Wc[ii]/Ru - 2.5;

        // Atom: no rotation; linear: 1; non-linear: 3/2 (units of R)
        const label geom = spec.geometry();
        crotc[ii] = geom == 0 ? 0.0 : (geom == 1 ? 1.0 : 1.5);

        rotc[ii] = max(1.0, spec.Zrot(TSafe));
    }

    // Collision-integral ratios A*, B*, C* (Kee et al. Table 12.3)
    scalarSquareMatrix Astar(n, 0.0);
    scalarSquareMatrix Bstar(n, 0.0);
    scalarSquareMatrix Cstar(n, 0.0);

    for (label ii = 0; ii < n; ++ii)
    {
        for (label jj = 0; jj < n; ++jj)
        {
            scalar epsilonij, sigmaij, delta;
            pairParams(act[ii], act[jj], epsilonij, sigmaij, delta);

            const scalar Tstar = max(TSafe*kB/epsilonij, 1.0e-3);

            Astar(ii,jj) = MMCollisionIntegralTables::tableValue
            (
                MMCollisionIntegralTables::astar, Tstar, delta
            );
            Bstar(ii,jj) = MMCollisionIntegralTables::tableValue
            (
                MMCollisionIntegralTables::bstar, Tstar, delta
            );
            Cstar(ii,jj) = MMCollisionIntegralTables::tableValue
            (
                MMCollisionIntegralTables::cstar, Tstar, delta
            );
        }
    }

    // bdiff holds p*D for every pair [Pa m^2/s], as in Cantera's m_bdiff:
    // the diagonal is the "self" value fixed by the viscosity closure, the
    // off-diagonal entries are the binary diffusion coefficients times p
    scalarSquareMatrix bdiff(n, 0.0);

    for (label ii = 0; ii < n; ++ii)
    {
        bdiff(ii,ii) = 1.2*Ru*TSafe*max(muc[ii], small)*Astar(ii,ii)/Wc[ii];

        for (label jj = 0; jj < n; ++jj)
        {
            if (ii != jj)
            {
                bdiff(ii,jj) = pSafe*Djk(act[ii], act[jj], pSafe, TSafe);
            }
        }
    }

    scalarSquareMatrix L(3*n, 0.0);

    // L00,00
    {
        const scalar prefactor = 16.0*TSafe/25.0;

        for (label ii = 0; ii < n; ++ii)
        {
            scalar sum = -xc[ii]/bdiff(ii,ii);

            for (label kk = 0; kk < n; ++kk)
            {
                sum += xc[kk]/bdiff(ii,kk);
            }

            sum /= Wc[ii];

            for (label jj = 0; jj < n; ++jj)
            {
                L(ii,jj) = prefactor*xc[jj]*(Wc[jj]*sum + xc[ii]/bdiff(ii,jj));
            }

            L(ii,ii) = 0.0;
        }
    }

    // L00,10
    {
        const scalar prefactor = 1.6*TSafe;

        for (label jj = 0; jj < n; ++jj)
        {
            const scalar xj = xc[jj];
            const scalar wj = Wc[jj];
            scalar sum = 0.0;

            for (label ii = 0; ii < n; ++ii)
            {
                L(ii, jj + n) =
                    -prefactor*xc[ii]*xj*Wc[ii]*(1.2*Cstar(jj,ii) - 1.0)
                   /((wj + Wc[ii])*bdiff(jj,ii));

                sum -= L(ii, jj + n);
            }

            L(jj, jj + n) += sum;
        }
    }

    // L10,00
    for (label jj = 0; jj < n; ++jj)
    {
        for (label ii = 0; ii < n; ++ii)
        {
            L(ii + n, jj) = L(jj, ii + n);
        }
    }

    // L10,10
    {
        const scalar prefactor = 16.0*TSafe/25.0;
        const scalar fiveover3pi = 5.0/(3.0*constant::mathematical::pi);

        for (label jj = 0; jj < n; ++jj)
        {
            const scalar xj = xc[jj];
            const scalar wj = Wc[jj];
            const scalar constant1 = prefactor*xj;
            const scalar wjsq = wj*wj;
            const scalar constant2 = 13.75*wjsq;
            const scalar constant3 = crotc[jj]/rotc[jj];
            const scalar constant4 = 7.5*wjsq;
            const scalar fourmj = 4.0*wj;
            const scalar threemjsq = 3.0*wjsq;
            scalar sum = 0.0;

            for (label ii = 0; ii < n; ++ii)
            {
                const scalar sumwij = Wc[ii] + wj;
                const scalar term1 = bdiff(ii,jj)*sumwij*sumwij;
                const scalar term2 =
                    fourmj*Astar(ii,jj)
                   *(1.0 + fiveover3pi*(constant3 + crotc[ii]/rotc[ii]));

                L(ii + n, jj + n) =
                    constant1*xc[ii]*Wc[ii]/(wj*term1)
                   *(constant2 - threemjsq*Bstar(ii,jj) - term2*wj);

                sum += xc[ii]/term1
                   *(
                        constant4 + Wc[ii]*Wc[ii]*(6.25 - 3.0*Bstar(ii,jj))
                      + term2*Wc[ii]
                    );
            }

            L(jj + n, jj + n) -= constant1*sum;
        }
    }

    // L10,01 and L01,10
    {
        const scalar prefactor = 32.0*TSafe/(5.0*constant::mathematical::pi);

        for (label jj = 0; jj < n; ++jj)
        {
            if (cinc[jj] > 0.001)
            {
                const scalar constant =
                    prefactor*Wc[jj]*xc[jj]*crotc[jj]/(cinc[jj]*rotc[jj]);

                scalar sum = 0.0;

                for (label ii = 0; ii < n; ++ii)
                {
                    L(ii + n, jj + 2*n) =
                        constant*Astar(jj,ii)*xc[ii]/((Wc[jj] + Wc[ii])*bdiff(jj,ii));

                    sum += L(ii + n, jj + 2*n);
                }

                L(jj + n, jj + 2*n) += sum;
            }
        }

        for (label jj = 0; jj < n; ++jj)
        {
            for (label ii = 0; ii < n; ++ii)
            {
                L(ii + 2*n, jj + n) = L(jj + n, ii + 2*n);
            }
        }
    }

    // L01,01
    for (label ii = 0; ii < n; ++ii)
    {
        if (cinc[ii] > 0.001)
        {
            const scalar constant1 = 4.0*TSafe*xc[ii]/cinc[ii];
            const scalar constant2 =
                12.0*Wc[ii]*crotc[ii]/(5.0*constant::mathematical::pi*cinc[ii]*rotc[ii]);

            scalar sum = 0.0;

            for (label kk = 0; kk < n; ++kk)
            {
                const scalar diffi = bdiff(ii,kk);

                L(kk + 2*n, ii + 2*n) = 0.0;
                sum += xc[kk]/diffi;

                if (kk != ii)
                {
                    sum += xc[kk]*Astar(ii,kk)*constant2/(Wc[kk]*diffi);
                }
            }

            L(ii + 2*n, ii + 2*n) =
                -8.0/constant::mathematical::pi*Wc[ii]*xc[ii]*xc[ii]*crotc[ii]
               /(cinc[ii]*cinc[ii]*Ru*max(muc[ii], small)*rotc[ii])
              - constant1*sum;
        }
        else
        {
            L(ii + 2*n, ii + 2*n) = 1.0;
        }
    }

    scalarField b(3*n, 0.0);

    for (label kk = 0; kk < n; ++kk)
    {
        b[kk + n] = xc[kk];
        b[kk + 2*n] = cinc[kk] > 0.001 ? xc[kk] : 0.0;
    }

    scalarField a = b;

    solve(L, a);

    for (label ii = 0; ii < n; ++ii)
    {
        dt[act[ii]] = 1.6/Ru*Wc[ii]*xc[ii]*a[ii];
    }

}


template<class ThermoType>
Foam::scalar Foam::kineticTheoryMulticomponentMixture<ThermoType>::DTi
(
    const label i,
    const scalarField& y,
    const scalar p,
    const scalar T
) const
{
    scalarField dt;

    DTi(dt, y, p, T);

    return dt[i];
}


// ************************************************************************* //
