//
// Term Sums.h: collects the integrals over the inner three coordinates, so that the terms can be
//  formed once for each (r1, r2, r3) point instead of at every quadrature point.
//
// Every term is r1^k r2^l r3^n r12^m r13^p r23^q times one of four integrands (C and S for each of
//  the two symmetries).  Add() sums over the angular integration, in which only one of r12, r13 or
//  r23 changes, Flush() multiplies in the powers of the other two, and Apply() forms the terms.
//
#pragma once
#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <vector>

class TermSums
{
public:
	// The coordinate that changes during the angular integration
	enum Variable { R12 = 0, R13 = 1, R23 = 2 };

	TermSums(const std::vector<rPowers> &Powers, int NumPowers, Variable Phi)
		: Powers(Powers), NumPowers(NumPowers), Phi(Phi), A(Phi == R12 ? R13 : R12), B(Phi == R23 ? R13 : R23)
	{
		int MaxK = 0, MaxL = 0, MaxN = 0;
		Dim[R12] = Dim[R13] = Dim[R23] = 1;
		MaxSum = 0;
		for (int n = 0; n < NumPowers; n++) {
			const rPowers &rp = Powers[n], &rp2 = Powers[NumPowers+n];
			MaxK = std::max({MaxK, (int)rp.ki, (int)rp2.ki});
			MaxL = std::max({MaxL, (int)rp.li, (int)rp2.li});
			MaxN = std::max(MaxN, (int)rp.ni);
			Dim[R12] = std::max(Dim[R12], rp.mi+1);
			Dim[R13] = std::max(Dim[R13], rp.pi+1);
			Dim[R23] = std::max(Dim[R23], rp.qi+1);
			MaxSum = std::max(MaxSum, rp.mi + rp.pi + rp.qi);
		}
		Stride[R23] = 1;
		Stride[R13] = Dim[R23];
		Stride[R12] = Dim[R23]*Dim[R13];
		G.assign(4*Dim[Phi], 0.0L);
		H.assign(4*(size_t)Dim[R12]*Dim[R13]*Dim[R23], 0.0L);
		R1.resize(MaxK+1);
		R2.resize(MaxL+1);
		R3.resize(MaxN+1);
	}

	// One point of the angular integration, where r is the value of the changing coordinate
	void Add(long double r, long double C1, long double S1, long double C2, long double S2)
	{
		long double Pow = 1.0L;
		for (int e = 0; e < Dim[Phi]; e++) {
			G[4*e] += Pow*C1;
			G[4*e+1] += Pow*S1;
			G[4*e+2] += Pow*C2;
			G[4*e+3] += Pow*S2;
			Pow *= r;
		}
	}

	// End of an angular integration.  ra and rb are the two fixed coordinates, in the order r12, r13, r23.
	void Flush(long double ra, long double rb, long double Coeff)
	{
		long double PowA = Coeff;
		for (int a = 0; a < Dim[A] && a <= MaxSum; a++) {
			long double Weight = PowA;
			for (int b = 0; b < Dim[B] && a+b <= MaxSum; b++) {
				for (int e = 0; e < Dim[Phi] && a+b+e <= MaxSum; e++) {
					long double *h = &H[4*(size_t)(a*Stride[A] + b*Stride[B] + e*Stride[Phi])];
					for (int c = 0; c < 4; c++)
						h[c] += Weight*G[4*e+c];
				}
				Weight *= rb;
			}
			PowA *= ra;
		}
		std::fill(G.begin(), G.end(), 0.0L);
	}

	// Adds the contribution of this (r1, r2, r3) point to every term.
	template <class T>
	void Apply(long double r1, long double r2, long double r3, std::vector<T> &AResults, std::vector<T> &BResults)
	{
		SetPowers(R1, r1);
		SetPowers(R2, r2);
		SetPowers(R3, r3);
		for (int n = 0; n < NumPowers; n++) {
			const rPowers &rp = Powers[n], &rp2 = Powers[NumPowers+n];
			// Both symmetries use the powers of r12, r3, r13 and r23 from the first.
			const long double *h = &H[4*(size_t)(rp.mi*Stride[R12] + rp.pi*Stride[R13] + rp.qi*Stride[R23])];
			long double Phi1 = R1[rp.ki] * R2[rp.li] * R3[rp.ni];
			long double Phi2 = R1[rp2.ki] * R2[rp2.li] * R3[rp.ni];
			AResults[n] += Phi1*h[0];
			BResults[n] += Phi1*h[1];
			AResults[NumPowers+n] += Phi2*h[2];
			BResults[NumPowers+n] += Phi2*h[3];
		}
		std::fill(H.begin(), H.end(), 0.0L);
	}

private:
	static void SetPowers(std::vector<long double> &Pow, long double r)
	{
		Pow[0] = 1.0L;
		for (size_t i = 1; i < Pow.size(); i++)
			Pow[i] = Pow[i-1]*r;
	}

	const std::vector<rPowers> &Powers;
	const int NumPowers;
	const Variable Phi, A, B;
	int Dim[3], Stride[3], MaxSum;
	std::vector<long double> G, H, R1, R2, R3;
};
