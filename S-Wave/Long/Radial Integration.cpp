//
// Radial Integration.cpp: the S-wave long-long and short-long integrals as radial quadratures.
//
// With r1 held fixed, the integral over (r2, r12) and the integral over (r3, r13) only depend on
//  each other through r23.  A power of r23 is expanded in Legendre polynomials of the angle
//  between r2 and r3 (R. A. Sack, J. Math. Phys. 5, 245 (1964)),
//
//      r23^nu = sum over L of R_L(r2, r3) P_L(cos theta23),
//
//  and after averaging over the azimuthal angle, P_L(cos theta23) becomes
//  P_L(cos theta12) P_L(cos theta13).  Each side is then projected onto P_L on its own, and what
//  is left for each L is a two-dimensional integral over r2 and r3 with the kernel R_L.
//  R_L is a finite sum for even nu.  For odd nu it has a kink at r2 = r3, which is handled by
//  integrating across the kink within the panel that contains it.
//
// The other places where the integrands are not smooth are also made panel boundaries (r2 = r1
//  and r3 = r1), and the upper half of the r12 range is integrated in terms of rho.
//

#include <algorithm>
#include <cmath>
#include <iostream>
#include <set>
#include <vector>
#include <mkl_cblas.h>
#include <omp.h>
#include "Radial Integration.h"
using namespace std;

namespace {

const double Pi = 3.14159265358979323846;

struct Rule { vector <double> x, w; };

// Gauss-Legendre points and weights on [-1, 1]
Rule Legendre(int n)
{
	Rule r;
	r.x.resize(n);
	r.w.resize(n);
	for (int i = 0; i < n; i++) {
		double x = cos(Pi * (n - i - 0.25) / (n + 0.5)), dp = 0.0;
		for (int it = 0; it < 100; it++) {
			double p0 = 1.0, p1 = x;
			for (int l = 1; l < n; l++) {
				double p2 = ((2*l + 1)*x*p1 - l*p0) / (l + 1);
				p0 = p1;
				p1 = p2;
			}
			dp = n * (x*p1 - p0) / (x*x - 1.0);
			double dx = p1 / dp;
			x -= dx;
			if (fabs(dx) < 1e-15)
				break;
		}
		r.x[i] = x;
		r.w[i] = 2.0 / ((1.0 - x*x) * dp*dp);
	}
	return r;
}

// Distance beyond which r^Power exp(-Decay r) can be neglected
double Cutoff(double Decay, int Power)
{
	double R = 50.0 / Decay;
	for (int i = 0; i < 20; i++)
		R = (37.0 + Power*log(R)) / Decay;
	return R;
}

// Points and rules that do not depend on r1
struct Setup
{
	RadialSettings s;
	double Kappa, Mu, Rmax, R1max;
	Rule Panel, Inner, R1;
	// For the panel containing the kink: the points either side of each node, their weights, and
	//  the Lagrange polynomials of the panel nodes evaluated at them (all on [-1, 1]).
	vector <Rule> Sub;
	vector <vector <double> > Basis;

	Setup(const RadialSettings &Settings, double Kappa, double Mu, double Rmax, double R1max)
		: s(Settings), Kappa(Kappa), Mu(Mu), Rmax(Rmax), R1max(R1max),
		  Panel(Legendre(Settings.PanelPoints)), Inner(Legendre(Settings.InnerPoints))
	{
		const int p = s.PanelPoints;
		const Rule g = Legendre(p + 6);
		for (int i = 0; i < p; i++) {
			const double x = Panel.x[i];
			Rule sub;
			for (size_t k = 0; k < g.x.size(); k++) {
				sub.x.push_back((g.x[k] + 1)*(x + 1)/2 - 1);
				sub.w.push_back(g.w[k]*(x + 1)/2);
			}
			for (size_t k = 0; k < g.x.size(); k++) {
				sub.x.push_back((g.x[k] + 1)*(1 - x)/2 + x);
				sub.w.push_back(g.w[k]*(1 - x)/2);
			}
			vector <double> basis(sub.x.size()*p, 1.0);
			for (size_t k = 0; k < sub.x.size(); k++)
				for (int j = 0; j < p; j++)
					for (int m = 0; m < p; m++)
						if (m != j)
							basis[k*p + j] *= (sub.x[k] - Panel.x[m]) / (Panel.x[j] - Panel.x[m]);
			Sub.push_back(sub);
			Basis.push_back(basis);
		}

		// The r1 rule
		vector <double> Edges = { 0.0, 0.25, 0.6, 1.2, 2.2, 3.6, 5.5, 8, 11.5, 16, 22, 30, 41, 55, 72 };
		for (double e = 90.0; e < R1max; e *= 1.3)
			Edges.push_back(e);
		Edges.push_back(R1max);
		const Rule r = Legendre(s.R1Points);
		for (size_t k = 0; k+1 < Edges.size(); k++) {
			const double a = Edges[k], b = Edges[k+1];
			if (b <= a)
				continue;
			for (int i = 0; i < s.R1Points; i++) {
				R1.x.push_back((r.x[i] + 1)*(b - a)/2 + a);
				R1.w.push_back(r.w[i]*(b - a)/2);
			}
		}
	}

	// Panel boundaries for r2 and r3
	vector <double> Edges(double r1) const
	{
		set <double> All = { 0.0, Rmax, r1, 0.5, 1.5, 3, 6, 12, 25, 45, 70 };
		for (double d : { 0.3, 1.0, 2.5, 5.0, 10.0, 18.0, 30.0, 48.0 }) {
			All.insert(r1 - d);
			All.insert(r1 + d);
		}
		for (double e = 100.0; e < Rmax; e *= 1.35)
			All.insert(e);
		vector <double> Out(1, 0.0);
		for (double v : All)
			if (v > 0.0 && v <= Rmax && (v - Out.back() > 0.12 || v == r1 || v == Rmax))
				Out.push_back(v);
		return Out;
	}
};

// The radial points for one r1, and the values of r12 (equally r13) that go with each of them
struct Grid
{
	const Setup &S;
	double r1;
	vector <double> Edges, r, w;
	int n, NumL, NumX, NumXp;
	// r12 points for functions of rho: x[node][q], with weights that include one power of r12
	vector <double> x, wx, rho, P;    // P[(L*n + node)*NumX + q] = P_L(cos theta12)
	// r12 points for plain powers
	vector <double> xp, wxp, Pp;

	Grid(const Setup &S, double r1) : S(S), r1(r1), Edges(S.Edges(r1)), NumL(S.s.LMax + 1)
	{
		for (size_t k = 0; k+1 < Edges.size(); k++) {
			const double a = Edges[k], b = Edges[k+1];
			for (int i = 0; i < S.s.PanelPoints; i++) {
				r.push_back((S.Panel.x[i] + 1)*(b - a)/2 + a);
				w.push_back(S.Panel.w[i]*(b - a)/2);
			}
		}
		n = (int)r.size();
		const int m = S.s.InnerPoints;
		NumX = 2*m;
		NumXp = m;
		x.resize((size_t)n*NumX);
		wx.resize(x.size());
		rho.resize(x.size());
		xp.resize((size_t)n*NumXp);
		wxp.resize(xp.size());

		for (int i = 0; i < n; i++) {
			const double lo = fabs(r1 - r[i]), hi = r1 + r[i], mid = (lo + hi)/2;
			const double Sum2 = 2*(r1*r1 + r[i]*r[i]);
			const double RhoLo = fabs(r1 - r[i])/2, RhoMid = sqrt(max(Sum2 - mid*mid, 0.0))/2;
			for (int q = 0; q < m; q++) {
				const double t = S.Inner.x[q], tw = S.Inner.w[q];
				// Lower half in r12
				const size_t a = (size_t)i*NumX + q;
				x[a] = (t + 1)/2*(mid - lo) + lo;
				wx[a] = tw/2*(mid - lo)*x[a];
				rho[a] = sqrt(max(Sum2 - x[a]*x[a], 0.0))/2;
				// Upper half in rho, where r12 dr12 = -4 rho drho
				const size_t b = a + m;
				rho[b] = (t + 1)/2*(RhoMid - RhoLo) + RhoLo;
				x[b] = sqrt(max(Sum2 - 4*rho[b]*rho[b], 0.0));
				wx[b] = tw/2*(RhoMid - RhoLo)*4*rho[b];

				const size_t c = (size_t)i*NumXp + q;
				xp[c] = (t + 1)/2*(hi - lo) + lo;
				wxp[c] = tw/2*(hi - lo)*xp[c];
			}
		}
		Project(x, NumX, P);
		Project(xp, NumXp, Pp);
	}

	void Project(const vector <double> &X, int Num, vector <double> &Poly) const
	{
		Poly.resize((size_t)NumL*n*Num);
		const size_t Stride = (size_t)n*Num;
		for (int i = 0; i < n; i++) {
			for (int q = 0; q < Num; q++) {
				const size_t a = (size_t)i*Num + q;
				const double c = min(max((r1*r1 + r[i]*r[i] - X[a]*X[a]) / (2*r1*r[i]), -1.0), 1.0);
				double p0 = 1.0, p1 = c;
				Poly[a] = p0;
				if (NumL > 1)
					Poly[Stride + a] = p1;
				for (int l = 1; l+1 < NumL; l++) {
					const double p2 = ((2*l + 1)*c*p1 - l*p0) / (l + 1);
					Poly[(l + 1)*Stride + a] = p2;
					p0 = p1;
					p1 = p2;
				}
			}
		}
	}
};

// Integrals of P_L times x^(m+Shift) times f over r12, for m = 0 .. NumM-1.  f may be null for 1.
//  The result is indexed [(L*n + node)*NumM + m].
vector <double> Projections(const Grid &g, const vector <double> &X, const vector <double> &W, const vector <double> &Poly, int Num,
	const double *f, int NumM, int Shift)
{
	vector <double> Out((size_t)g.NumL*g.n*NumM, 0.0), v(NumM);
	const size_t Stride = (size_t)g.n*Num;
	for (int i = 0; i < g.n; i++) {
		for (int q = 0; q < Num; q++) {
			const size_t a = (size_t)i*Num + q;
			double t = W[a] * (f ? f[a] : 1.0);
			if (Shift == -1)
				t /= X[a];
			for (int m = 0; m < NumM; m++) {
				v[m] = t;
				t *= X[a];
			}
			for (int L = 0; L < g.NumL; L++) {
				const double p = Poly[L*Stride + a];
				double *o = &Out[((size_t)L*g.n + i)*NumM];
				for (int m = 0; m < NumM; m++)
					o[m] += p*v[m];
			}
		}
	}
	return Out;
}

bool IsPolynomial(int nu) { return nu >= 0 && nu % 2 == 0; }

// The number of values of L needed for r23^nu
int NumberOfL(int nu, int LMax) { return IsPolynomial(nu) ? min(nu/2, LMax) + 1 : LMax + 1; }

// Sack's radial functions R_L for r23^nu, with lo and hi the smaller and larger of r2 and r3
void Sack(int nu, int Num, double lo, double hi, double *R)
{
	const double t = lo/hi, z = t*t;
	double c = 1.0, tL = 1.0, Scale = 1.0;
	if (nu < 0)
		Scale = 1.0/hi;
	else
		for (int i = 0; i < nu; i++)
			Scale *= hi;
	for (int L = 0; L < Num; L++) {
		// Hypergeometric function, which terminates for every integer nu
		const int SMax = IsPolynomial(nu) ? nu/2 - L : (nu + 1)/2;
		const double a = L - nu/2.0, b = -(nu + 1)/2.0, cc = L + 1.5;
		double F = 1.0, Term = 1.0;
		for (int s = 0; s < SMax; s++) {
			Term *= (a + s)*(b + s)/((cc + s)*(s + 1))*z;
			F += Term;
		}
		R[L] = Scale*c*tL*F;
		c *= (-nu/2.0 + L)/(0.5 + L);
		tL *= t;
	}
}

// W[(L*n + i)*n + j]: the integral over r3 of R_L(r_i, r3) g(r3) as a sum over g(r_j)
void Kernels(const Setup &S, const Grid &g, int nu, vector <double> &W)
{
	const int n = g.n, p = S.s.PanelPoints, Num = NumberOfL(nu, S.s.LMax);
	vector <double> R(Num);
	W.assign((size_t)Num*n*n, 0.0);
	for (int i = 0; i < n; i++) {
		for (int j = 0; j < n; j++) {
			Sack(nu, Num, min(g.r[i], g.r[j]), max(g.r[i], g.r[j]), R.data());
			for (int L = 0; L < Num; L++)
				W[((size_t)L*n + i)*n + j] = R[L]*g.w[j];
		}
	}
	if (IsPolynomial(nu))
		return;  // No kink

	for (size_t k = 0; k+1 < g.Edges.size(); k++) {
		const double a = g.Edges[k], b = g.Edges[k+1];
		for (int i = 0; i < p; i++) {
			const size_t Row = k*p + i;
			const double ri = g.r[Row];
			for (int L = 0; L < Num; L++)
				for (int j = 0; j < p; j++)
					W[((size_t)L*n + Row)*n + k*p + j] = 0.0;
			const Rule &Sub = S.Sub[i];
			for (size_t q = 0; q < Sub.x.size(); q++) {
				const double s = (Sub.x[q] + 1)*(b - a)/2 + a;
				Sack(nu, Num, min(s, ri), max(s, ri), R.data());
				for (int L = 0; L < Num; L++) {
					const double Value = R[L]*Sub.w[q]*(b - a)/2;
					for (int j = 0; j < p; j++)
						W[((size_t)L*n + Row)*n + k*p + j] += Value*S.Basis[i][q*p + j];
				}
			}
		}
	}
}

// sin(k rho)/(k rho), the cut-off cos(k rho)/(k rho), and the part of L acting on the latter that
//  does not come from the potential
void CuspFunctions(double rho, double Kappa, double Mu, double &Sine, double &Cosine, double &Local)
{
	const double e = exp(-Mu*rho), c = cos(Kappa*rho)/(Kappa*rho);
	Sine = sin(Kappa*rho)/(Kappa*rho);
	Cosine = c*(-expm1(-Mu*rho) - e*Mu*rho/2);
	Local = Kappa*Mu/2*e*(1 + Mu*rho)*Sine + Mu*Mu*Mu*rho/4*e*c;
}


// The long-long integrals.  Only the exchange terms need a two-dimensional treatment.
void LongLong(const Setup &S, int sf, double &CLC, double &CLS, double &SLS)
{
	double Total[3] = { 0.0, 0.0, 0.0 };  // CLC, CLS and SLS

	#pragma omp parallel for schedule(dynamic,1)
	for (int i1 = 0; i1 < (int)S.R1.x.size(); i1++) {
		const double r1 = S.R1.x[i1];
		const Grid g(S, r1);
		const int n = g.n, NumL = g.NumL;
		vector <double> fS(g.x.size()), fC(g.x.size()), fL(g.x.size());
		for (size_t a = 0; a < g.x.size(); a++) {
			CuspFunctions(g.rho[a], S.Kappa, S.Mu, fS[a], fC[a], fL[a]);
			const double e12 = exp(-g.x[a]/2);
			fS[a] *= e12;
			fC[a] *= e12;
			fL[a] *= e12;
		}
		// Each side is indexed [L*n + node]
		auto Side = [&](const vector <double> &f, int Shift) {
			vector <double> y = Projections(g, g.x, g.wx, g.P, g.NumX, f.data(), 1, Shift);
			for (size_t a = 0; a < y.size(); a++)
				y[a] *= g.r[a % n]*exp(-g.r[a % n]);
			return y;
		};
		const vector <double> yS = Side(fS, 0), yC = Side(fC, 0), yL = Side(fL, 0), ySx = Side(fS, -1), yCx = Side(fC, -1);
		vector <double> W;
		Kernels(S, g, -1, W);

		auto Sum = [&](const vector <double> &y) {  // The L = 0 term integrated over r
			double s = 0.0;
			for (int i = 0; i < n; i++)
				s += y[i]*g.w[i];
			return s;
		};
		auto SumOverR = [&](const vector <double> &y) {
			double s = 0.0;
			for (int i = 0; i < n; i++)
				s += y[i]*g.w[i]/g.r[i];
			return s;
		};

		const vector <double> *Two[3] = { &yC, &yS, &yS }, *Three[3] = { &yC, &yC, &yS };
		const vector <double> *TwoX[3] = { &yCx, &ySx, &ySx }, *ThreeX[3] = { &yCx, &yCx, &ySx };
		double Value[3];
		for (int c = 0; c < 3; c++) {
			const double Y2 = Sum(*Two[c]), Y3 = Sum(*Three[c]);
			Value[c] = 2/r1*Y2*Y3 - 2*SumOverR(*Two[c])*Y3 - 2*Y2*Sum(*ThreeX[c]);
			if (c == 0)
				Value[c] += Sum(yL)*Y3;
			// 2/r23
			double r23 = 0.0;
			for (int L = 0; L < NumL; L++) {
				for (int i = 0; i < n; i++) {
					double Inner = 0.0;
					const double *Row = &W[((size_t)L*n + i)*n];
					for (int j = 0; j < n; j++)
						Inner += Row[j] * (*Three[c])[(size_t)L*n + j];
					r23 += (*Two[c])[(size_t)L*n + i] * g.w[i] * Inner;
				}
			}
			Value[c] += 2*r23;
		}
		#pragma omp critical(radial)
		for (int c = 0; c < 3; c++)
			Total[c] += S.R1.w[i1]*Value[c];
	}

	// The direct term of (C, LC) reduces to an integral over rho alone.
	const Rule r = Legendre(40);
	const int NumPanels = 40;
	const double Width = 60.0/S.Mu/NumPanels;
	double Direct = 0.0;
	for (int k = 0; k < NumPanels; k++) {
		for (size_t q = 0; q < r.x.size(); q++) {
			const double rho = (k + (r.x[q] + 1)/2)*Width;
			double Sine, Cosine, Local;
			CuspFunctions(rho, S.Kappa, S.Mu, Sine, Cosine, Local);
			Direct += r.w[q]*Width/2 * rho*rho * Cosine * Local;
		}
	}

	CLC = S.Kappa*(2*Direct + sf*Total[0]);
	CLS = S.Kappa*sf*Total[1];
	SLS = S.Kappa*sf*Total[2];
}


// The integrals of every term with the two long-range functions
void ShortLong(const Setup &S, const vector <rPowers> &PowerTable, int Omega, double Alpha, double Beta, double Gamma, int sf,
	vector <double> &AResults, vector <double> &BResults)
{
	const int N = Omega + 1, NumTerms = (int)PowerTable.size();
	// The pairs of powers (l,m), equally (n,p)
	vector <int> PairL, PairM;
	vector <int> Index(N*N, -1);
	for (int l = 0; l < N; l++) {
		for (int m = 0; l+m < N; m++) {
			Index[l*N + m] = (int)PairL.size();
			PairL.push_back(l);
			PairM.push_back(m);
		}
	}
	const int NumPairs = (int)PairL.size(), NumR1 = (int)S.R1.x.size();
	AResults.assign(NumTerms, 0.0);
	BResults.assign(NumTerms, 0.0);
	int Prog = 0;

	#pragma omp parallel for schedule(dynamic,1)
	for (int i1 = 0; i1 < NumR1; i1++) {
		const double r1 = S.R1.x[i1];
		const Grid g(S, r1);
		const int n = g.n, NumL = g.NumL;
		const size_t Block = (size_t)n*NumPairs;  // One value of L

		vector <double> fS(g.x.size()), fC(g.x.size()), fL(g.x.size());
		for (size_t a = 0; a < g.x.size(); a++) {
			CuspFunctions(g.rho[a], S.Kappa, S.Mu, fS[a], fC[a], fL[a]);
			const double e12 = exp(-g.x[a]/2);
			fS[a] *= e12;
			fC[a] *= e12;
			fL[a] *= e12;
		}

		// Turns projections indexed [(L*n + node)*N + m] into [(L*n + node)*NumPairs + pair],
		//  multiplied by r^(l+1) exp(-Decay r) and optionally the radial weight.
		auto Take = [&](const vector <double> &y, double Decay, bool Weighted) {
			vector <double> Out((size_t)NumL*Block);
			for (int i = 0; i < n; i++) {
				vector <double> rl(N);
				rl[0] = g.r[i]*exp(-Decay*g.r[i]) * (Weighted ? g.w[i] : 1.0);
				for (int l = 1; l < N; l++)
					rl[l] = rl[l-1]*g.r[i];
				for (int L = 0; L < NumL; L++) {
					double *o = &Out[L*Block + (size_t)i*NumPairs];
					const double *v = &y[((size_t)L*n + i)*N];
					for (int a = 0; a < NumPairs; a++)
						o[a] = v[PairM[a]]*rl[PairL[a]];
				}
			}
			return Out;
		};

		const vector <double> yC = Projections(g, g.x, g.wx, g.P, g.NumX, fC.data(), N, 0);
		const vector <double> yS = Projections(g, g.x, g.wx, g.P, g.NumX, fS.data(), N, 0);
		const vector <double> yL = Projections(g, g.x, g.wx, g.P, g.NumX, fL.data(), N, 0);
		const vector <double> yP = Projections(g, g.xp, g.wxp, g.Pp, g.NumXp, nullptr, N, 0);
		const vector <double> yPx = Projections(g, g.xp, g.wxp, g.Pp, g.NumXp, nullptr, N, -1);

		// Side 0 is the direct term and side 1 the exchange term.
		struct Side { vector <double> C, Sine, Loc, X, XInv, MC, MS; } Sides[2];
		for (int s = 0; s < 2; s++) {
			const double WaveDecay = s == 0 ? Beta : Gamma, OtherDecay = (s == 0 ? Gamma : Beta) + 1.0;
			Side &d = Sides[s];
			d.C = Take(yC, WaveDecay, true);
			d.Sine = Take(yS, WaveDecay, true);
			d.Loc = Take(yL, WaveDecay, true);
			d.X = Take(yP, OtherDecay, false);
			d.XInv = Take(yPx, OtherDecay, false);
			// The wave side combined with the parts of the potential that go with it
			d.MC.resize(d.C.size());
			d.MS.resize(d.C.size());
			for (size_t a = 0; a < d.C.size(); a++) {
				const int i = (int)((a % Block)/NumPairs);
				const double Pot = 2/r1 - 2/g.r[i];
				d.MC[a] = Pot*d.C[a] + d.Loc[a];
				d.MS[a] = Pot*d.Sine[a];
			}
		}

		// Out[s][c][q] is [wave pair][other pair]; c = 0 for the cosine (A) and 1 for the sine (B).
		vector <double> Out[2][2];
		for (int s = 0; s < 2; s++)
			for (int c = 0; c < 2; c++)
				Out[s][c].assign((size_t)N*NumPairs*NumPairs, 0.0);

		vector <double> W, KX[2], KXInv[2], Below[2];
		auto Apply = [&](int Num, const vector <double> &X, vector <double> &Result) {
			Result.resize((size_t)Num*Block);
			for (int L = 0; L < Num; L++)
				cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, n, NumPairs, n, 1.0, &W[(size_t)L*n*n], n,
					&X[L*Block], NumPairs, 0.0, &Result[L*Block], NumPairs);
		};
		// Adds Scale * (sum over L and node of Y[wave pair] * K[other pair])
		auto Dot = [&](double Scale, const vector <double> &Y, const vector <double> &K, double *Result) {
			const int Rows = (int)(K.size()/NumPairs);
			cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, NumPairs, NumPairs, Rows, Scale, Y.data(), NumPairs,
				K.data(), NumPairs, 1.0, Result, NumPairs);
		};

		for (int nu = -1; nu < N; nu++) {
			Kernels(S, g, nu, W);
			const int Num = NumberOfL(nu, S.s.LMax);
			for (int s = 0; s < 2; s++) {
				Apply(Num, Sides[s].X, KX[s]);
				if (nu >= 0) {
					Apply(Num, Sides[s].XInv, KXInv[s]);
					const Side &d = Sides[s];
					for (int c = 0; c < 2; c++) {
						double *o = &Out[s][c][(size_t)nu*NumPairs*NumPairs];
						Dot(1.0, c == 0 ? d.MC : d.MS, KX[s], o);
						Dot(-2.0, c == 0 ? d.C : d.Sine, KXInv[s], o);
						Dot(2.0, c == 0 ? d.C : d.Sine, Below[s], o);  // 2/r23 times r23^nu
					}
				}
				Below[s] = KX[s];
			}
		}

		vector <double> r1Pow(N);
		r1Pow[0] = S.R1.w[i1]*exp(-Alpha*r1);
		for (int k = 1; k < N; k++)
			r1Pow[k] = r1Pow[k-1]*r1;

		#pragma omp critical(radial)
		{
			for (int t = 0; t < NumTerms; t++) {
				const rPowers &rp = PowerTable[t];
				const size_t a = Index[rp.li*N + rp.mi], b = Index[rp.ni*N + rp.pi], q = (size_t)rp.qi*NumPairs*NumPairs;
				AResults[t] += r1Pow[rp.ki] * (Out[0][0][q + a*NumPairs + b] + sf*Out[1][0][q + b*NumPairs + a]);
				BResults[t] += r1Pow[rp.ki] * (Out[0][1][q + a*NumPairs + b] + sf*Out[1][1][q + b*NumPairs + a]);
			}
			WriteProgress(string("Radial integration"), Prog, NumR1);
		}
	}

	const double Constant = 2*sqrt(2.0)*Pi*sqrt(S.Kappa);
	for (int t = 0; t < NumTerms; t++) {
		AResults[t] *= Constant;
		BResults[t] *= Constant;
	}
}

}  // namespace


bool GetRadialSettings(const string &Name, RadialSettings &Settings)
{
	if (Name == "coarse")
		Settings = { 8, 24, 8, 20 };
	else if (Name == "medium")
		Settings = { 10, 28, 10, 28 };
	else if (Name == "fine")
		Settings = { 12, 34, 12, 38 };
	else
		return false;
	return true;
}


void RadialIntegration(const RadialSettings &Settings, const vector <rPowers> &PowerTable, int Omega, double Alpha, double Beta, double Gamma,
	double Kappa, double Mu, int sf, vector <double> &ARow, vector <double> &B, double &SLS)
{
	// The long-long integrands decay like exp(-r) in each radius.
	RadialSettings LongSettings = Settings;
	LongSettings.LMax += 6;
	LongSettings.R1Points += 2;
	const Setup LongSetup(LongSettings, Kappa, Mu, 100.0, 72.0);
	cout << "Starting long-long radial integration at " << ShowTime() << endl;
	LongLong(LongSetup, sf, ARow[0], B[0], SLS);

	const Setup ShortSetup(Settings, Kappa, Mu, max(100.0, Cutoff(min(Beta, Gamma), Omega + 2)), max(90.0, Cutoff(Alpha, Omega + 2)));
	cout << "Starting short-long radial integration at " << ShowTime() << endl;
	vector <double> AResults, BResults;
	ShortLong(ShortSetup, PowerTable, Omega, Alpha, Beta, Gamma, sf, AResults, BResults);
	for (size_t t = 0; t < PowerTable.size(); t++) {
		ARow[t+1] = AResults[t];
		B[t+1] = BResults[t];
	}
}
