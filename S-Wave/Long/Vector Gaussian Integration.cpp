//
// Vector Gaussian Integration.cpp: the short-range - long-range integrals for all terms at once.
//
// Every term is r1^k r2^l r12^m r3^n r13^p r23^q times the same integrand, so rather than add up
//  all of the terms at every quadrature point, the integrals over the inner three coordinates are
//  first collected into a table H[m][p][q] of powers of r12, r13 and r23.  The terms are then
//  formed from that table once for each (r1, r2, r3) point.
//

#include <math.h>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <vector>
#include <omp.h>
#include "Ps-H Scattering.h"
using namespace std;

extern double PI;

namespace {

// The precision of the integrals.  Using long double here is several times slower, as it cannot be vectorized.
typedef double Real;

enum IntegralType {
	Qi0,        // Terms without r23, integrated over r12, r13 and phi23
	Qi0R23,     // The 2/r23 potential for those terms, integrated over r23, r12 and phi13
	QiGt0       // Terms with r23, integrated over r12, r13 and phi23
};

struct Quadrature {
	IntegralType Type;
	vector <Real> r1x, r1w;              // Gauss-Laguerre in r1, already scaled by alpha
	vector <Real> Leg2x, Leg2w, Lag2x, Lag2w;
	vector <Real> Leg3x, Leg3w, Lag3x, Lag3w;
	vector <Real> Ax, Aw, Bx, Bw;        // The two inner Gauss-Legendre rules
	vector <Real> CosPhi;
	Real beta, gamma, kappa, mu, sf, CuspR2, CuspR3;
};


// Abscissa j and weight for r2 or r3: Gauss-Legendre over [0,split] and then Gauss-Laguerre over
//  [split,inf), or only Gauss-Laguerre if the cusp is unimportant.
inline bool Radial(Real split, Real Cusp, Real Decay, int j, const vector <Real> &LegX, const vector <Real> &LegW,
	const vector <Real> &LagX, const vector <Real> &LagW, Real &r, Real &w)
{
	int nLeg = (int)LegX.size(), nLag = (int)LagX.size();
	if (split > Cusp) {
		if (j >= nLag) return false;
		r = LagX[j] / Decay;
		w = LagW[j] / Decay;
	}
	else if (j < nLeg) {
		r = LegX[j] * split/2 + split/2;
		w = LegW[j] * exp(-Decay*r) * split/2;
	}
	else {
		r = (LagX[j-nLeg] + split*Decay) / Decay;
		w = LagW[j-nLeg] * exp(-Decay*split) / Decay;
	}
	return true;
}


// Fills HA and HB, indexed by (m*N+p)*N+q with m+p+q < N, for one (r1, r2, r3) point.
//  Coeff contains the outer three weights.
template <int N>
void InnerIntegrals(const Quadrature &Q, Real r1, Real r2, Real r3, Real Coeff, Real *HA, Real *HB)
{
	const Real kappa = Q.kappa, mu = Q.mu, sf = Q.sf, MuCubed = mu*mu*mu;
	const Real Sqrt2Inv = 0.70710678118654752440;
	const int nA = (int)Q.Ax.size(), nB = (int)Q.Bx.size(), nPhi = (int)Q.CosPhi.size();

	for (int t = 0; t < N*N*N; t++) { HA[t] = 0; HB[t] = 0; }

	if (Q.Type == Qi0R23) {
		const Real a23 = fabs(r2-r3), b23 = fabs(r2+r3), a12 = fabs(r1-r2), b12 = fabs(r1+r2);
		Coeff *= r1 * r3 * PI/nPhi * (b12-a12) * (b23-a23) * Sqrt2Inv * sqrt(kappa);

		for (int k = 0; k < nB; k++) {  // r23 integration
			const Real r23 = Q.Bx[k] * (b23-a23)/2 + (a23+b23)/2;
			const Real Cos23 = (r2*r2 + r3*r3 - r23*r23) / (2*r2*r3), Sin23 = sqrt(1 - Cos23*Cos23);

			for (int p = 0; p < nA; p++) {  // r12 integration
				const Real r12 = Q.Ax[p] * (b12-a12)/2 + (a12+b12)/2;
				const Real Cos12 = (r1*r1 + r2*r2 - r12*r12) / (2*r1*r2), Sin12 = sqrt(1 - Cos12*Cos12);
				const Real rho = sqrt(2*(r1*r1 + r2*r2) - r12*r12) / 2;
				// All terms are multiplied by 2/r23, which cancels the r23 from the volume element.
				const Real CoeffNew = Coeff * r12 * Q.Aw[p] * Q.Bw[k] * 2;
				const Real ExpR12R3 = exp(-(r12/2 + r3));
				const Real Ret1S = ExpR12R3 * sin(kappa*rho) / (kappa*rho);
				const Real Ret1C = ExpR12R3 * cos(kappa*rho) / (kappa*rho) * (1 - exp(-mu*rho)*(1 + mu*rho/2));
				Real GA[N] = {}, GB[N] = {};

				for (int m = 0; m < nPhi; m++) {  // phi13 integration
					const Real r13 = sqrt(r1*r1 + r3*r3 - 2*r1*r3*(Sin12*Sin23*Q.CosPhi[m] + Cos12*Cos23));
					const Real rhop = sqrt(2*(r1*r1 + r3*r3) - r13*r13) / 2;
					const Real ExpR13R2 = exp(-(r13/2 + r2));
					const Real Ret2C = ExpR13R2 * cos(kappa*rhop) / (kappa*rhop) * (1 - exp(-mu*rhop)*(1 + mu*rhop/2));
					const Real Ret2S = ExpR13R2 * sin(kappa*rhop) / (kappa*rhop);
					const Real fA = (Ret1C + sf*Ret2C) * CoeffNew;  // PhiLC
					const Real fB = (Ret1S + sf*Ret2S) * CoeffNew;  // PhiLS
					Real Pow = 1;
					for (int e = 0; e < N; e++) { GA[e] += Pow*fA; GB[e] += Pow*fB; Pow *= r13; }
				}

				Real Pow = 1;
				for (int m = 0; m < N; m++) {
					for (int e = 0; e < N-m; e++) { HA[(m*N+e)*N] += Pow*GA[e]; HB[(m*N+e)*N] += Pow*GB[e]; }
					Pow *= r12;
				}
			}
		}
		return;
	}

	const Real a12 = fabs(r1-r2), b12 = fabs(r1+r2), a13 = fabs(r1-r3), b13 = fabs(r1+r3);
	const int nQ = Q.Type == QiGt0 ? N : 1;  // Number of powers of r23
	Coeff *= sqrt(kappa) * Sqrt2Inv * PI/nPhi * (b12-a12) * (b13-a13) * r2 * r3;

	for (int k = 0; k < nA; k++) {  // r12 integration
		const Real r12 = Q.Ax[k] * (b12-a12)/2 + (a12+b12)/2;
		const Real Cos12 = (r1*r1 + r2*r2 - r12*r12) / (2*r1*r2), Sin12 = sqrt(1 - Cos12*Cos12);
		const Real rho = sqrt(2*(r1*r1 + r2*r2) - r12*r12) / 2;
		const Real SinKRho = sin(kappa*rho) / (kappa*rho), CosKRho = cos(kappa*rho) / (kappa*rho);
		const Real ExpMuRho = exp(-mu*rho), ExpR12R3 = exp(-(r12/2 + r3));
		const Real Pot2 = 2/r1 - 2/r3 - 2/r12;
		const Real Cut1 = CosKRho * (1 - ExpMuRho*(1 + mu*rho/2));
		const Real Loc1 = kappa*mu/2*ExpMuRho*(1 + mu*rho)*SinKRho + MuCubed*rho/4*ExpMuRho*CosKRho;
		const Real Ret1S = ExpR12R3 * SinKRho;
		Real KA[N*N] = {}, KB[N*N] = {};  // Indexed by p*N+q

		for (int p = 0; p < nB; p++) {  // r13 integration
			const Real r13 = Q.Bx[p] * (b13-a13)/2 + (a13+b13)/2;
			const Real rhop = sqrt(2*(r1*r1 + r3*r3) - r13*r13) / 2;
			const Real SinKRhop = sin(kappa*rhop) / (kappa*rhop), CosKRhop = cos(kappa*rhop) / (kappa*rhop);
			const Real ExpMuRhop = exp(-mu*rhop), ExpR13R2 = exp(-(r13/2 + r2));
			const Real Pot1 = 2/r1 - 2/r2 - 2/r13;
			const Real Cut2 = CosKRhop * (1 - ExpMuRhop*(1 + mu*rhop/2));
			const Real Loc2 = kappa*mu/2*ExpMuRhop*(1 + mu*rhop)*SinKRhop + MuCubed*rhop/4*ExpMuRhop*CosKRhop;
			const Real Ret2S = ExpR13R2 * SinKRhop;
			const Real CoeffNew = Coeff * Q.Aw[k] * Q.Bw[p] * r12 * r13;
			// Everything except the 2/r23 potential
			const Real fA = ((Loc1 + Pot1*Cut1)*ExpR12R3 + sf*(Loc2 + Pot2*Cut2)*ExpR13R2) * CoeffNew;
			const Real fB = (Pot1*Ret1S + sf*Pot2*Ret2S) * CoeffNew;

			if (Q.Type == Qi0) {  // The integrand does not depend on phi23, and the 2/r23 part is done separately.
				Real Pow = 1;
				for (int e = 0; e < N; e++) { KA[e*N] += Pow*fA; KB[e*N] += Pow*fB; Pow *= r13; }
				continue;
			}

			// The part multiplying 2/r23
			const Real hA = (Cut1*ExpR12R3 + sf*Cut2*ExpR13R2) * CoeffNew;
			const Real hB = (Ret1S + sf*Ret2S) * CoeffNew;
			const Real Cos13 = (r1*r1 + r3*r3 - r13*r13) / (2*r1*r3), Sin13 = sqrt(1 - Cos13*Cos13);
			Real G[N] = {}, J[N] = {};  // Sums of r23^q and of (2/r23) r23^q over phi23

			for (int m = 0; m < nPhi; m++) {  // phi23 integration
				const Real r23 = sqrt(r2*r2 + r3*r3 - 2*r2*r3*(Sin12*Sin13*Q.CosPhi[m] + Cos12*Cos13));
				const Real TwoOverR23 = 2/r23;
				Real Pow = 1;
				for (int q = 0; q < N; q++) { G[q] += Pow; J[q] += Pow*TwoOverR23; Pow *= r23; }
			}

			Real Pow = 1;
			for (int e = 0; e < N; e++) {
				for (int q = 0; q < N-e; q++) {
					KA[e*N+q] += Pow*(fA*G[q] + hA*J[q]);
					KB[e*N+q] += Pow*(fB*G[q] + hB*J[q]);
				}
				Pow *= r13;
			}
		}

		Real Pow = 1;
		for (int m = 0; m < N; m++) {
			for (int p = 0; p < N-m; p++) {
				for (int q = 0; q < nQ && q < N-m-p; q++) {
					HA[(m*N+p)*N+q] += Pow*KA[p*N+q];
					HB[(m*N+p)*N+q] += Pow*KB[p*N+q];
				}
			}
			Pow *= r12;
		}
	}
}


template <int N>
void Integrate(const Quadrature &Q, const char *Desc, vector <double> &AResults, vector <double> &BResults, int NumPowers, const vector <rPowers> &Powers)
{
	const int nR1 = (int)Q.r1x.size();
	const int n2 = (int)(Q.Leg2x.size() + Q.Lag2x.size()), n3 = (int)(Q.Leg3x.size() + Q.Lag3x.size());
	int Prog = 0;

	#pragma omp parallel for schedule(dynamic,1)
	for (int i = 0; i < nR1; i++) {  // r1 integration
		vector <Real> TempA(NumPowers, 0), TempB(NumPowers, 0), HA(N*N*N), HB(N*N*N);
		const Real r1 = Q.r1x[i];
		Real r2, r3, w2, w3;

		for (int j = 0; j < n2; j++) {  // r2 integration
			if (!Radial(r1, Q.CuspR2, Q.beta, j, Q.Leg2x, Q.Leg2w, Q.Lag2x, Q.Lag2w, r2, w2))
				break;
			for (int g = 0; g < n3; g++) {  // r3 integration
				// The cusp in r3 is at r2 for the 2/r23 term and at r1 otherwise.
				if (!Radial(Q.Type == Qi0R23 ? r2 : r1, Q.CuspR3, Q.gamma, g, Q.Leg3x, Q.Leg3w, Q.Lag3x, Q.Lag3w, r3, w3))
					break;
				InnerIntegrals<N>(Q, r1, r2, r3, w3 * w2 * Q.r1w[i], HA.data(), HB.data());

				Real r1Pow[N], r2Pow[N], r3Pow[N];
				r1Pow[0] = r2Pow[0] = r3Pow[0] = 1;
				for (int e = 1; e < N; e++) {
					r1Pow[e] = r1Pow[e-1]*r1;
					r2Pow[e] = r2Pow[e-1]*r2;
					r3Pow[e] = r3Pow[e-1]*r3;
				}
				for (int n = 0; n < NumPowers; n++) {
					const rPowers &rp = Powers[n];
					const Real Phi = r1Pow[rp.ki] * r2Pow[rp.li] * r3Pow[rp.ni];
					const int h = (rp.mi*N + rp.pi)*N + (Q.Type == QiGt0 ? rp.qi : 0);
					TempA[n] += Phi * HA[h];
					TempB[n] += Phi * HB[h];
				}
			}
		}

		#pragma omp critical(build)
		{
			for (int n = 0; n < NumPowers; n++) {
				AResults[n] += TempA[n];
				BResults[n] += TempB[n];
			}
			WriteProgress(string(Desc), Prog, nR1);
		}
	}
}


// Selects the version of Integrate compiled for this value of Omega.
template <int N>
void Dispatch(int Omega, const Quadrature &Q, const char *Desc, vector <double> &AResults, vector <double> &BResults, int NumPowers, const vector <rPowers> &Powers)
{
	if (Omega + 1 == N)
		Integrate<N>(Q, Desc, AResults, BResults, NumPowers, Powers);
	else
		Dispatch<N+1>(Omega, Q, Desc, AResults, BResults, NumPowers, Powers);
}

const int MaxOmega = 11;

template <>
void Dispatch<MaxOmega+2>(int Omega, const Quadrature &, const char *, vector <double> &, vector <double> &, int, const vector <rPowers> &)
{
	cerr << "Omega = " << Omega << " is larger than MaxOmega = " << MaxOmega << " in Vector Gaussian Integration.cpp." << endl;
	exit(10);
}


void Rule(int (*Gauss)(vector <long double> &, vector <long double> &, int), int n, vector <Real> &x, vector <Real> &w)
{
	vector <long double> Abscissas, Weights;
	Gauss(Abscissas, Weights, n);
	x.assign(Abscissas.begin(), Abscissas.begin() + n);
	w.assign(Weights.begin(), Weights.begin() + n);
}


void Run(IntegralType Type, const char *Desc, vector <double> &AResults, vector <double> &BResults, int nR1, int nR2Leg, int nR2Lag, int nR3Leg, int nR3Lag,
	int nA, int nB, int nPhi, double CuspR2, double CuspR3, double kappa, double mu, int sf, int NumPowers, vector <rPowers> &Powers, int Omega)
{
	Quadrature Q;
	Q.Type = Type;
	Q.beta = Powers[0].beta;  Q.gamma = Powers[0].gamma;
	Q.kappa = kappa;  Q.mu = mu;  Q.sf = sf;
	Q.CuspR2 = CuspR2;  Q.CuspR3 = CuspR3;

	Rule(GaussLaguerre, nR1, Q.r1x, Q.r1w);
	for (int i = 0; i < nR1; i++) {
		Q.r1x[i] /= Powers[0].alpha;
		Q.r1w[i] /= Powers[0].alpha;
	}
	Rule(GaussLegendre, nR2Leg, Q.Leg2x, Q.Leg2w);
	Rule(GaussLaguerre, nR2Lag, Q.Lag2x, Q.Lag2w);
	Rule(GaussLegendre, nR3Leg, Q.Leg3x, Q.Leg3w);
	Rule(GaussLaguerre, nR3Lag, Q.Lag3x, Q.Lag3w);
	Rule(GaussLegendre, nA, Q.Ax, Q.Aw);
	Rule(GaussLegendre, nB, Q.Bx, Q.Bw);
	Q.CosPhi.resize(nPhi);
	for (int m = 1; m <= nPhi; m++)  // Gauss-Chebyshev in phi
		Q.CosPhi[m-1] = cos((2.0*m - 1.0)*PI/(2.0*nPhi));

	Dispatch<1>(Omega, Q, Desc, AResults, BResults, NumPowers, Powers);
}

}  // namespace


void VecGaussIntegrationPhi23_PhiLCBar_PhiLSBar(vector <double> &AResults, vector <double> &BResults, int nR1, int nR2Leg, int nR2Lag, int nR3Leg, int nR3Lag, int nR12, int nR13, int nPhi23, double CuspR2, double CuspR3, double kappa, double mu, int sf, int NumPowers, vector <rPowers> &Powers, int Omega)
{
	Run(Qi0, "PhiLS and PhiLC", AResults, BResults, nR1, nR2Leg, nR2Lag, nR3Leg, nR3Lag,
		nR12, nR13, nPhi23, CuspR2, CuspR3, kappa, mu, sf, NumPowers, Powers, Omega);
}


void VecGaussIntegrationPhi13_PhiLCBar_PhiLSBar_R23Term(vector <double> &AResults, vector <double> &BResults, int nR1, int nR2Leg, int nR2Lag, int nR3Leg, int nR3Lag, int nR12, int nPhi13, int nR23, double CuspR2, double CuspR3, double kappa, double mu, int sf, int NumPowers, vector <rPowers> &Powers, int Omega)
{
	Run(Qi0R23, "PhiLS and PhiLC R23", AResults, BResults, nR1, nR2Leg, nR2Lag, nR3Leg, nR3Lag,
		nR12, nR23, nPhi13, CuspR2, CuspR3, kappa, mu, sf, NumPowers, Powers, Omega);
}


void VecGaussIntegrationPhi23_PhiLCBar_PhiLSBar_Full(vector <double> &AResults, vector <double> &BResults, int nR1, int nR2Leg, int nR2Lag, int nR3Leg, int nR3Lag, int nR12, int nR13, int nPhi23, double CuspR2, double CuspR3, double kappa, double mu, int sf, int NumPowers, vector <rPowers> &Powers, int Omega)
{
	Run(QiGt0, "PhiLS and PhiLC full", AResults, BResults, nR1, nR2Leg, nR2Lag, nR3Leg, nR3Lag,
		nR12, nR13, nPhi23, CuspR2, CuspR3, kappa, mu, sf, NumPowers, Powers, Omega);
}
