//
// Radial Integration.h: an alternative to the direct quadrature for the S-wave long-long and
//  short-long integrals.  See Radial Integration.cpp.
//
#pragma once
#include <string>
#include <vector>
#include "Ps-H Scattering.h"

struct RadialSettings
{
	int PanelPoints;  // Gauss-Legendre points in each radial panel
	int InnerPoints;  // Points in r12 or r13 (the two halves of the range each get this many)
	int R1Points;     // Points in each r1 panel
	int LMax;         // Highest term kept in the Legendre expansions
};

// Fills in the settings for "coarse", "medium" or "fine".  Returns false for any other name.
bool GetRadialSettings(const std::string &Name, RadialSettings &Settings);

// Calculates the whole A row and B vector (entry 0 is the long-long term, then one entry per term
//  in PowerTable) and the SLS term.
void RadialIntegration(const RadialSettings &Settings, const std::vector<rPowers> &PowerTable, int Omega, double Alpha, double Beta, double Gamma,
	double Kappa, double Mu, int sf, std::vector<double> &ARow, std::vector<double> &B, double &SLS);
