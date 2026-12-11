#include <RVersion.h>
#include <TRandom.h>
#include <TDirectory.h>
#include <TProcessID.h>
#include <TLorentzVector.h>
#include <TVector3.h>
#include "TFile.h"

//Global Includes
#include "phool.h"
#include "getClass.h"
#include "recoConsts.h"
#include "Fun4AllServer.h"
#include "Fun4AllReturnCodes.h"

//Event Includes
#include "phool.h"
#include "getClass.h"
#include "PHCompositeNode.h"
#include "PHGlobal.h"
#include "PHSnglCentralTrack.h"
#include "utiCentrality.h"
#include "TrigLvl1.h"
#include "TriggerHelper.h"

//Track Includes
#include "PHCentralTrack.h"
#include "PHCentralTrackv24.h"

//EMCal includes
#include "emcClusterContent.h"

#include "MyEvent.h"
#include "MyCut.h"
#include "Run14AuAuCut.h"

#include "TOAD.h"
#include <iostream>
#include <fstream>

static const double Me = 0.000510998918;  // Particle Data Group 7-25-2004
static const double Me2 = Me*Me;
static const double c = 299792458;

ClassImp(DileptonAnalysis::Run14AuAuCut)

	using namespace DileptonAnalysis;

	namespace DileptonAnalysis
{
	void Run14AuAuCut::read_in_emcmap()
	{
		TOAD toad_loader("DileptonAnalysis");
		std::string fname = toad_loader.location("Run14AuAuEmcalDeadMap.txt");
		std::ifstream readmap( fname.c_str() );
		if ( !readmap.is_open() )
		{
			std::cout<<"Abort. Fail to read in emc map: "<<fname<<std::endl;
			exit(0);
		}

		for (int i = 0; i < 8; ++i)
		{
			for (int j = 0; j < 48; ++j)
			{
				for (int k = 0; k < 96; ++k)
				{
					EMCMAP[i][j][k] = 0;
				}
			}
		}
		int armsect = 0, ypos = 0, zpos = 0, status = 0;
		std::cout<<"reading EMCal dead map: "<<std::endl;
		while (readmap >> armsect >> ypos >> zpos >> status)
		{
			EMCMAP[armsect][ypos][zpos] = status;
		}
		readmap.close();
	}

	double Run14AuAuCut::get_eoverp_mean(int sect, double pt)
	{ // should match the master recalibrator
		if (sect<0 || sect>7) return -9999;

		float meanPbSc_par[6][3];
		float meanPbGl_par[2][5];   
		meanPbSc_par[0][0] = 0.933852;
		meanPbSc_par[0][1] = -0.524203;
		meanPbSc_par[0][2] = 0.292352;

		meanPbSc_par[1][0] = 0.91943;
		meanPbSc_par[1][1] = -0.646051;
		meanPbSc_par[1][2] = 0.437654;

		meanPbSc_par[2][0] = 0.93053;
		meanPbSc_par[2][1] = -0.269929;
		meanPbSc_par[2][2] = 0.263158;

		meanPbSc_par[3][0] = 0.939889;
		meanPbSc_par[3][1] = -0.473038;
		meanPbSc_par[3][2] = 0.285999;

		meanPbSc_par[4][0] = 0.944391;
		meanPbSc_par[4][1] = -0.597766;
		meanPbSc_par[4][2] = 0.342229;

		meanPbSc_par[5][0] = 0.943378;
		meanPbSc_par[5][1] = -0.516728;
		meanPbSc_par[5][2] = 0.326514;

		meanPbGl_par[0][0] = 0.753861;
		meanPbGl_par[0][1] = 0.515105;
		meanPbGl_par[0][2] = 9.57388;
		meanPbGl_par[0][3] = 1.02742;
		meanPbGl_par[0][4] = 10.0386;

		meanPbGl_par[1][0] = -0.0414852;
		meanPbGl_par[1][1] = 21.9119;
		meanPbGl_par[1][2] = 14.1471;
		meanPbGl_par[1][3] = 24.0883;
		meanPbGl_par[1][4] = 14.7064;
		if (sect<6)
		{ // PbSc
			return meanPbSc_par[sect][0]*pow(1+exp((meanPbSc_par[sect][1]-pt)/meanPbSc_par[sect][2]),-1);
		}
		else
		{
			return (meanPbGl_par[sect-6][0]+meanPbGl_par[sect-6][1]*pt+meanPbGl_par[sect-6][2]*pt*pt)/(1+meanPbGl_par[sect-6][3]*pt+meanPbGl_par[sect-6][4]*pt*pt);
		}

		return -9999;
	}

	double Run14AuAuCut::get_eoverp_sigma(int sect, double pt)
	{ // should match the master recalibrator
		if (sect<0 || sect>7) return -9999;

		float sigmaPbSc_params[6][4];
		float sigmaPbGl_params[2][5];
		sigmaPbSc_params[0][0] = 0.0830352;
		sigmaPbSc_params[0][1] = 0.000909991;
		sigmaPbSc_params[0][2] = 0.0410683;
		sigmaPbSc_params[0][3] = 0.900891;

		sigmaPbSc_params[1][0] = 0.0899572;
		sigmaPbSc_params[1][1] = 0.0010949;
		sigmaPbSc_params[1][2] = 0.0340413;
		sigmaPbSc_params[1][3] = 0.929485;

		sigmaPbSc_params[2][0] = 0.0863989;
		sigmaPbSc_params[2][1] = 0.00134776;
		sigmaPbSc_params[2][2] = 0.0303385;
		sigmaPbSc_params[2][3] = 0.910618;

		sigmaPbSc_params[3][0] = 0.0861372;
		sigmaPbSc_params[3][1] = 0.00129565;
		sigmaPbSc_params[3][2] = 0.0193427;
		sigmaPbSc_params[3][3] = 0.903529;

		sigmaPbSc_params[4][0] = 0.085615;
		sigmaPbSc_params[4][1] = 0.00105683;
		sigmaPbSc_params[4][2] = 0.017538;
		sigmaPbSc_params[4][3] = 0.896315;

		sigmaPbSc_params[5][0] = 0.0846969;
		sigmaPbSc_params[5][1] = 0.000789427;
		sigmaPbSc_params[5][2] = 0.0400465;
		sigmaPbSc_params[5][3] = 0.89107;

		sigmaPbGl_params[0][0] = 0.147539;
		sigmaPbGl_params[0][1] = -0.121329;
		sigmaPbGl_params[0][2] = 0.288375;
		sigmaPbGl_params[0][3] = -1.1896;
		sigmaPbGl_params[0][4] = 3.68693;

		sigmaPbGl_params[1][0] = 0.174377;
		sigmaPbGl_params[1][1] = -0.135625;
		sigmaPbGl_params[1][2] = 0.224303;
		sigmaPbGl_params[1][3] = -0.457599;
		sigmaPbGl_params[1][4] = 2.39171;
		if (sect<6)
		{ // PbSc
			return sigmaPbSc_params[sect][3]*sqrt((sigmaPbSc_params[sect][0]/sqrt(pt)*sigmaPbSc_params[sect][0]/sqrt(pt)) + sigmaPbSc_params[sect][1]*pt + sigmaPbSc_params[sect][2]*sigmaPbSc_params[sect][2]);
		}
		else
		{
			return (sigmaPbGl_params[sect-6][0]+sigmaPbGl_params[sect-6][1]*pt+sigmaPbGl_params[sect-6][2]*pt*pt)/(1+sigmaPbGl_params[sect-6][3]*pt+sigmaPbGl_params[sect-6][4]*pt*pt);
		}

		return -9999;
	}


	double Run14AuAuCut::get_emcdphi_mean_data(int charge, int sect, double zed, double pt)//get average emcdphi
	{ // should match the master recalibrator
		if (sect<0 || sect>7) return -9999;

		double LO_emcdphi_mean_p0[8][2][4] = {0};
		double LO_emcdphi_mean_p1[8][2][4] = {0};
		double LO_emcdphi_mean_p2[8][2][4] = {0};
		double HI_emcdphi_mean_p0[8][2][4] = {0};
		double HI_emcdphi_mean_p1[8][2][4] = {0};
		double HI_emcdphi_mean_p2[8][2][4] = {0};

		LO_emcdphi_mean_p0[0][0][0] = -0.00473403;
		LO_emcdphi_mean_p0[0][0][1] = 0.00357346;
		LO_emcdphi_mean_p0[0][0][2] = -0.00236043;
		LO_emcdphi_mean_p0[0][0][3] = 0.000302585;
		LO_emcdphi_mean_p0[0][1][0] = 0.00181046;
		LO_emcdphi_mean_p0[0][1][1] = -0.000253161;
		LO_emcdphi_mean_p0[0][1][2] = 0.00122275;
		LO_emcdphi_mean_p0[0][1][3] = -0.000204043;
		LO_emcdphi_mean_p0[1][0][0] = 0.00206216;
		LO_emcdphi_mean_p0[1][0][1] = -0.00503191;
		LO_emcdphi_mean_p0[1][0][2] = 0.00070188;
		LO_emcdphi_mean_p0[1][0][3] = -9.92756e-06;
		LO_emcdphi_mean_p0[1][1][0] = -0.000199996;
		LO_emcdphi_mean_p0[1][1][1] = 0.00311054;
		LO_emcdphi_mean_p0[1][1][2] = -0.000170853;
		LO_emcdphi_mean_p0[1][1][3] = -1.81788e-05;
		LO_emcdphi_mean_p0[2][0][0] = -0.000811647;
		LO_emcdphi_mean_p0[2][0][1] = -0.00193127;
		LO_emcdphi_mean_p0[2][0][2] = -0.000126063;
		LO_emcdphi_mean_p0[2][0][3] = 2.74402e-05;
		LO_emcdphi_mean_p0[2][1][0] = 0.00120851;
		LO_emcdphi_mean_p0[2][1][1] = 0.000371786;
		LO_emcdphi_mean_p0[2][1][2] = 0.00103661;
		LO_emcdphi_mean_p0[2][1][3] = -0.000166524;
		LO_emcdphi_mean_p0[3][0][0] = -0.00125561;
		LO_emcdphi_mean_p0[3][0][1] = -0.000559184;
		LO_emcdphi_mean_p0[3][0][2] = -0.00106984;
		LO_emcdphi_mean_p0[3][0][3] = 0.000168808;
		LO_emcdphi_mean_p0[3][1][0] = 0.000783348;
		LO_emcdphi_mean_p0[3][1][1] = 0.00145687;
		LO_emcdphi_mean_p0[3][1][2] = 0.000416582;
		LO_emcdphi_mean_p0[3][1][3] = -8.31393e-05;
		LO_emcdphi_mean_p0[4][0][0] = -0.00218698;
		LO_emcdphi_mean_p0[4][0][1] = 0.000793799;
		LO_emcdphi_mean_p0[4][0][2] = -0.00141939;
		LO_emcdphi_mean_p0[4][0][3] = 0.000208026;
		LO_emcdphi_mean_p0[4][1][0] = 0.00244057;
		LO_emcdphi_mean_p0[4][1][1] = -0.00123989;
		LO_emcdphi_mean_p0[4][1][2] = 0.0016966;
		LO_emcdphi_mean_p0[4][1][3] = -0.000254462;
		LO_emcdphi_mean_p0[5][0][0] = -0.00110818;
		LO_emcdphi_mean_p0[5][0][1] = -0.00114605;
		LO_emcdphi_mean_p0[5][0][2] = -0.000587443;
		LO_emcdphi_mean_p0[5][0][3] = 0.000102743;
		LO_emcdphi_mean_p0[5][1][0] = 0.00151435;
		LO_emcdphi_mean_p0[5][1][1] = 0.000535314;
		LO_emcdphi_mean_p0[5][1][2] = 0.000713062;
		LO_emcdphi_mean_p0[5][1][3] = -0.000107398;
		LO_emcdphi_mean_p0[6][0][0] = -0.00151024;
		LO_emcdphi_mean_p0[6][0][1] = -0.00296961;
		LO_emcdphi_mean_p0[6][0][2] = -0.000758468;
		LO_emcdphi_mean_p0[6][0][3] = 0.000128542;
		LO_emcdphi_mean_p0[6][1][0] = 0.00287303;
		LO_emcdphi_mean_p0[6][1][1] = 0.00184945;
		LO_emcdphi_mean_p0[6][1][2] = 0.00132383;
		LO_emcdphi_mean_p0[6][1][3] = -0.000227127;
		LO_emcdphi_mean_p0[7][0][0] = -0.00173773;
		LO_emcdphi_mean_p0[7][0][1] = -0.00227328;
		LO_emcdphi_mean_p0[7][0][2] = -0.00119055;
		LO_emcdphi_mean_p0[7][0][3] = 0.000219895;
		LO_emcdphi_mean_p0[7][1][0] = 0.00212261;
		LO_emcdphi_mean_p0[7][1][1] = 0.00205623;
		LO_emcdphi_mean_p0[7][1][2] = 0.00120036;
		LO_emcdphi_mean_p0[7][1][3] = -0.000208809;
		LO_emcdphi_mean_p1[0][0][0] = -2.63524e-07;
		LO_emcdphi_mean_p1[0][0][1] = 1.20544e-05;
		LO_emcdphi_mean_p1[0][0][2] = -3.57163e-06;
		LO_emcdphi_mean_p1[0][0][3] = 2.85906e-07;
		LO_emcdphi_mean_p1[0][1][0] = 2.42169e-05;
		LO_emcdphi_mean_p1[0][1][1] = -2.09276e-05;
		LO_emcdphi_mean_p1[0][1][2] = 7.94152e-06;
		LO_emcdphi_mean_p1[0][1][3] = -1.12953e-06;
		LO_emcdphi_mean_p1[1][0][0] = -1.29762e-05;
		LO_emcdphi_mean_p1[1][0][1] = 1.98056e-05;
		LO_emcdphi_mean_p1[1][0][2] = -8.70529e-06;
		LO_emcdphi_mean_p1[1][0][3] = 1.13694e-06;
		LO_emcdphi_mean_p1[1][1][0] = 2.02779e-05;
		LO_emcdphi_mean_p1[1][1][1] = -2.86549e-05;
		LO_emcdphi_mean_p1[1][1][2] = 9.92798e-06;
		LO_emcdphi_mean_p1[1][1][3] = -1.12054e-06;
		LO_emcdphi_mean_p1[2][0][0] = -4.88818e-06;
		LO_emcdphi_mean_p1[2][0][1] = -5.84362e-06;
		LO_emcdphi_mean_p1[2][0][2] = 3.89851e-06;
		LO_emcdphi_mean_p1[2][0][3] = -5.54631e-07;
		LO_emcdphi_mean_p1[2][1][0] = -4.68902e-06;
		LO_emcdphi_mean_p1[2][1][1] = -5.64677e-06;
		LO_emcdphi_mean_p1[2][1][2] = 2.55666e-06;
		LO_emcdphi_mean_p1[2][1][3] = -3.62584e-07;
		LO_emcdphi_mean_p1[3][0][0] = -1.49239e-05;
		LO_emcdphi_mean_p1[3][0][1] = 4.7935e-06;
		LO_emcdphi_mean_p1[3][0][2] = -2.40141e-06;
		LO_emcdphi_mean_p1[3][0][3] = 4.41681e-07;
		LO_emcdphi_mean_p1[3][1][0] = -1.1337e-05;
		LO_emcdphi_mean_p1[3][1][1] = -5.28602e-06;
		LO_emcdphi_mean_p1[3][1][2] = 3.1398e-06;
		LO_emcdphi_mean_p1[3][1][3] = -5.98538e-07;
		LO_emcdphi_mean_p1[4][0][0] = 1.1106e-06;
		LO_emcdphi_mean_p1[4][0][1] = 7.89476e-06;
		LO_emcdphi_mean_p1[4][0][2] = -4.82231e-06;
		LO_emcdphi_mean_p1[4][0][3] = 8.61927e-07;
		LO_emcdphi_mean_p1[4][1][0] = 1.39583e-05;
		LO_emcdphi_mean_p1[4][1][1] = -1.1621e-05;
		LO_emcdphi_mean_p1[4][1][2] = 4.03377e-06;
		LO_emcdphi_mean_p1[4][1][3] = -5.24157e-07;
		LO_emcdphi_mean_p1[5][0][0] = -7.93922e-06;
		LO_emcdphi_mean_p1[5][0][1] = 1.30367e-05;
		LO_emcdphi_mean_p1[5][0][2] = -4.20021e-06;
		LO_emcdphi_mean_p1[5][0][3] = 5.80075e-07;
		LO_emcdphi_mean_p1[5][1][0] = 7.86273e-06;
		LO_emcdphi_mean_p1[5][1][1] = -8.61364e-06;
		LO_emcdphi_mean_p1[5][1][2] = 2.4234e-06;
		LO_emcdphi_mean_p1[5][1][3] = -3.65941e-07;
		LO_emcdphi_mean_p1[6][0][0] = -8.47167e-06;
		LO_emcdphi_mean_p1[6][0][1] = 1.18331e-05;
		LO_emcdphi_mean_p1[6][0][2] = -4.43263e-06;
		LO_emcdphi_mean_p1[6][0][3] = 8.18182e-07;
		LO_emcdphi_mean_p1[6][1][0] = 5.54763e-06;
		LO_emcdphi_mean_p1[6][1][1] = -1.14669e-05;
		LO_emcdphi_mean_p1[6][1][2] = 4.61732e-06;
		LO_emcdphi_mean_p1[6][1][3] = -7.16255e-07;
		LO_emcdphi_mean_p1[7][0][0] = -3.91098e-06;
		LO_emcdphi_mean_p1[7][0][1] = 9.66206e-07;
		LO_emcdphi_mean_p1[7][0][2] = 9.63541e-08;
		LO_emcdphi_mean_p1[7][0][3] = 1.79018e-07;
		LO_emcdphi_mean_p1[7][1][0] = -6.5934e-06;
		LO_emcdphi_mean_p1[7][1][1] = 3.01235e-06;
		LO_emcdphi_mean_p1[7][1][2] = -2.38325e-06;
		LO_emcdphi_mean_p1[7][1][3] = 1.39508e-07;
		LO_emcdphi_mean_p2[0][0][0] = 2.21357e-07;
		LO_emcdphi_mean_p2[0][0][1] = -2.80872e-07;
		LO_emcdphi_mean_p2[0][0][2] = 2.24603e-07;
		LO_emcdphi_mean_p2[0][0][3] = 3.54217e-08;
		LO_emcdphi_mean_p2[0][1][0] = 1.46737e-08;
		LO_emcdphi_mean_p2[0][1][1] = -1.46749e-07;
		LO_emcdphi_mean_p2[0][1][2] = -3.9096e-08;
		LO_emcdphi_mean_p2[0][1][3] = -5.71942e-08;
		LO_emcdphi_mean_p2[1][0][0] = 2.7735e-07;
		LO_emcdphi_mean_p2[1][0][1] = -3.98757e-07;
		LO_emcdphi_mean_p2[1][0][2] = 2.86566e-07;
		LO_emcdphi_mean_p2[1][0][3] = 2.50032e-08;
		LO_emcdphi_mean_p2[1][1][0] = -3.27287e-08;
		LO_emcdphi_mean_p2[1][1][1] = -1.92311e-07;
		LO_emcdphi_mean_p2[1][1][2] = -3.18002e-08;
		LO_emcdphi_mean_p2[1][1][3] = -5.52074e-08;
		LO_emcdphi_mean_p2[2][0][0] = 4.72686e-08;
		LO_emcdphi_mean_p2[2][0][1] = -6.28293e-08;
		LO_emcdphi_mean_p2[2][0][2] = 1.14814e-07;
		LO_emcdphi_mean_p2[2][0][3] = 5.52912e-08;
		LO_emcdphi_mean_p2[2][1][0] = -2.92039e-07;
		LO_emcdphi_mean_p2[2][1][1] = 1.92188e-07;
		LO_emcdphi_mean_p2[2][1][2] = -2.08988e-07;
		LO_emcdphi_mean_p2[2][1][3] = -3.36277e-08;
		LO_emcdphi_mean_p2[3][0][0] = 5.49431e-07;
		LO_emcdphi_mean_p2[3][0][1] = -9.06884e-07;
		LO_emcdphi_mean_p2[3][0][2] = 6.09512e-07;
		LO_emcdphi_mean_p2[3][0][3] = -1.91162e-08;
		LO_emcdphi_mean_p2[3][1][0] = 1.26295e-07;
		LO_emcdphi_mean_p2[3][1][1] = -3.52392e-07;
		LO_emcdphi_mean_p2[3][1][2] = 3.34253e-08;
		LO_emcdphi_mean_p2[3][1][3] = -6.73487e-08;
		LO_emcdphi_mean_p2[4][0][0] = 3.04243e-07;
		LO_emcdphi_mean_p2[4][0][1] = -3.33283e-07;
		LO_emcdphi_mean_p2[4][0][2] = 2.76883e-07;
		LO_emcdphi_mean_p2[4][0][3] = 2.70396e-08;
		LO_emcdphi_mean_p2[4][1][0] = -5.46325e-07;
		LO_emcdphi_mean_p2[4][1][1] = 8.91091e-07;
		LO_emcdphi_mean_p2[4][1][2] = -5.85736e-07;
		LO_emcdphi_mean_p2[4][1][3] = 1.6862e-08;
		LO_emcdphi_mean_p2[5][0][0] = 1.35894e-07;
		LO_emcdphi_mean_p2[5][0][1] = -5.05403e-08;
		LO_emcdphi_mean_p2[5][0][2] = 1.59485e-07;
		LO_emcdphi_mean_p2[5][0][3] = 4.0205e-08;
		LO_emcdphi_mean_p2[5][1][0] = -2.10379e-07;
		LO_emcdphi_mean_p2[5][1][1] = 2.38625e-07;
		LO_emcdphi_mean_p2[5][1][2] = -2.13474e-07;
		LO_emcdphi_mean_p2[5][1][3] = -3.77191e-08;
		LO_emcdphi_mean_p2[6][0][0] = 1.6753e-07;
		LO_emcdphi_mean_p2[6][0][1] = -5.09762e-08;
		LO_emcdphi_mean_p2[6][0][2] = 1.19041e-07;
		LO_emcdphi_mean_p2[6][0][3] = 5.32614e-08;
		LO_emcdphi_mean_p2[6][1][0] = -4.11568e-07;
		LO_emcdphi_mean_p2[6][1][1] = 4.53523e-07;
		LO_emcdphi_mean_p2[6][1][2] = -3.06784e-07;
		LO_emcdphi_mean_p2[6][1][3] = -2.69369e-08;
		LO_emcdphi_mean_p2[7][0][0] = 4.79526e-07;
		LO_emcdphi_mean_p2[7][0][1] = -6.61813e-07;
		LO_emcdphi_mean_p2[7][0][2] = 4.32276e-07;
		LO_emcdphi_mean_p2[7][0][3] = -5.9562e-10;
		LO_emcdphi_mean_p2[7][1][0] = -1.21492e-07;
		LO_emcdphi_mean_p2[7][1][1] = 1.33655e-07;
		LO_emcdphi_mean_p2[7][1][2] = -1.60851e-07;
		LO_emcdphi_mean_p2[7][1][3] = -4.37751e-08;

		HI_emcdphi_mean_p0[0][0][0] = -0.000445296;
		HI_emcdphi_mean_p0[0][0][1] = -0.00314382;
		HI_emcdphi_mean_p0[0][0][2] = 0.00188213;
		HI_emcdphi_mean_p0[0][0][3] = -0.00126938;
		HI_emcdphi_mean_p0[0][1][0] = -0.00037617;
		HI_emcdphi_mean_p0[0][1][1] = 0.00574492;
		HI_emcdphi_mean_p0[0][1][2] = -0.00708534;
		HI_emcdphi_mean_p0[0][1][3] = 0.00434878;
		HI_emcdphi_mean_p0[1][0][0] = -0.000608157;
		HI_emcdphi_mean_p0[1][0][1] = -0.000986281;
		HI_emcdphi_mean_p0[1][0][2] = -0.00253328;
		HI_emcdphi_mean_p0[1][0][3] = 0.00148213;
		HI_emcdphi_mean_p0[1][1][0] = 0.000372338;
		HI_emcdphi_mean_p0[1][1][1] = 0.00257647;
		HI_emcdphi_mean_p0[1][1][2] = -0.0010084;
		HI_emcdphi_mean_p0[1][1][3] = 0.0010048;
		HI_emcdphi_mean_p0[2][0][0] = -0.00072958;
		HI_emcdphi_mean_p0[2][0][1] = -0.00138652;
		HI_emcdphi_mean_p0[2][0][2] = -0.00188767;
		HI_emcdphi_mean_p0[2][0][3] = 0.00112821;
		HI_emcdphi_mean_p0[2][1][0] = 0.000568153;
		HI_emcdphi_mean_p0[2][1][1] = -0.000618321;
		HI_emcdphi_mean_p0[2][1][2] = 0.0051853;
		HI_emcdphi_mean_p0[2][1][3] = -0.00274911;
		HI_emcdphi_mean_p0[3][0][0] = -0.000612548;
		HI_emcdphi_mean_p0[3][0][1] = -0.000972994;
		HI_emcdphi_mean_p0[3][0][2] = -0.0025141;
		HI_emcdphi_mean_p0[3][0][3] = 0.00133653;
		HI_emcdphi_mean_p0[3][1][0] = 0.000702389;
		HI_emcdphi_mean_p0[3][1][1] = 0.00039542;
		HI_emcdphi_mean_p0[3][1][2] = 0.00276431;
		HI_emcdphi_mean_p0[3][1][3] = -0.00128565;
		HI_emcdphi_mean_p0[4][0][0] = -0.000450712;
		HI_emcdphi_mean_p0[4][0][1] = -0.000777441;
		HI_emcdphi_mean_p0[4][0][2] = -0.00239807;
		HI_emcdphi_mean_p0[4][0][3] = 0.00125667;
		HI_emcdphi_mean_p0[4][1][0] = 0.000255109;
		HI_emcdphi_mean_p0[4][1][1] = 0.00205307;
		HI_emcdphi_mean_p0[4][1][2] = 0.00053033;
		HI_emcdphi_mean_p0[4][1][3] = -0.000243949;
		HI_emcdphi_mean_p0[5][0][0] = -0.000227066;
		HI_emcdphi_mean_p0[5][0][1] = -0.00280896;
		HI_emcdphi_mean_p0[5][0][2] = 0.000637125;
		HI_emcdphi_mean_p0[5][0][3] = -0.000258415;
		HI_emcdphi_mean_p0[5][1][0] = 0.000504577;
		HI_emcdphi_mean_p0[5][1][1] = -0.000108064;
		HI_emcdphi_mean_p0[5][1][2] = 0.00475284;
		HI_emcdphi_mean_p0[5][1][3] = -0.00264111;
		HI_emcdphi_mean_p0[6][0][0] = -0.000159377;
		HI_emcdphi_mean_p0[6][0][1] = -0.00448037;
		HI_emcdphi_mean_p0[6][0][2] = -0.000284145;
		HI_emcdphi_mean_p0[6][0][3] = -4.47791e-05;
		HI_emcdphi_mean_p0[6][1][0] = 0.00155244;
		HI_emcdphi_mean_p0[6][1][1] = 0.00155769;
		HI_emcdphi_mean_p0[6][1][2] = 0.0051125;
		HI_emcdphi_mean_p0[6][1][3] = -0.00260074;
		HI_emcdphi_mean_p0[7][0][0] = -0.000913896;
		HI_emcdphi_mean_p0[7][0][1] = -0.00202836;
		HI_emcdphi_mean_p0[7][0][2] = -0.00385047;
		HI_emcdphi_mean_p0[7][0][3] = 0.0018582;
		HI_emcdphi_mean_p0[7][1][0] = 0.000697218;
		HI_emcdphi_mean_p0[7][1][1] = 0.00382709;
		HI_emcdphi_mean_p0[7][1][2] = 0.000181967;
		HI_emcdphi_mean_p0[7][1][3] = 0.000325274;
		HI_emcdphi_mean_p1[0][0][0] = 8.23228e-06;
		HI_emcdphi_mean_p1[0][0][1] = 9.58501e-06;
		HI_emcdphi_mean_p1[0][0][2] = -1.51165e-05;
		HI_emcdphi_mean_p1[0][0][3] = 8.38533e-06;
		HI_emcdphi_mean_p1[0][1][0] = 1.50771e-05;
		HI_emcdphi_mean_p1[0][1][1] = -2.85287e-05;
		HI_emcdphi_mean_p1[0][1][2] = 5.41745e-05;
		HI_emcdphi_mean_p1[0][1][3] = -3.2243e-05;
		HI_emcdphi_mean_p1[1][0][0] = 3.36727e-06;
		HI_emcdphi_mean_p1[1][0][1] = -2.88456e-05;
		HI_emcdphi_mean_p1[1][0][2] = 5.90364e-05;
		HI_emcdphi_mean_p1[1][0][3] = -3.41734e-05;
		HI_emcdphi_mean_p1[1][1][0] = -2.51907e-06;
		HI_emcdphi_mean_p1[1][1][1] = 1.39953e-05;
		HI_emcdphi_mean_p1[1][1][2] = -3.02779e-05;
		HI_emcdphi_mean_p1[1][1][3] = 1.68297e-05;
		HI_emcdphi_mean_p1[2][0][0] = -4.12643e-06;
		HI_emcdphi_mean_p1[2][0][1] = -2.6239e-05;
		HI_emcdphi_mean_p1[2][0][2] = 4.63429e-05;
		HI_emcdphi_mean_p1[2][0][3] = -2.53019e-05;
		HI_emcdphi_mean_p1[2][1][0] = -5.22509e-06;
		HI_emcdphi_mean_p1[2][1][1] = -1.3779e-05;
		HI_emcdphi_mean_p1[2][1][2] = 2.06896e-05;
		HI_emcdphi_mean_p1[2][1][3] = -1.14843e-05;
		HI_emcdphi_mean_p1[3][0][0] = -1.11181e-05;
		HI_emcdphi_mean_p1[3][0][1] = -2.65569e-05;
		HI_emcdphi_mean_p1[3][0][2] = 4.55444e-05;
		HI_emcdphi_mean_p1[3][0][3] = -2.20178e-05;
		HI_emcdphi_mean_p1[3][1][0] = -1.79448e-05;
		HI_emcdphi_mean_p1[3][1][1] = 2.05226e-05;
		HI_emcdphi_mean_p1[3][1][2] = -3.48687e-05;
		HI_emcdphi_mean_p1[3][1][3] = 1.83606e-05;
		HI_emcdphi_mean_p1[4][0][0] = 8.80889e-06;
		HI_emcdphi_mean_p1[4][0][1] = -2.13517e-05;
		HI_emcdphi_mean_p1[4][0][2] = 3.35985e-05;
		HI_emcdphi_mean_p1[4][0][3] = -1.63254e-05;
		HI_emcdphi_mean_p1[4][1][0] = 1.77425e-07;
		HI_emcdphi_mean_p1[4][1][1] = 2.74082e-05;
		HI_emcdphi_mean_p1[4][1][2] = -4.74886e-05;
		HI_emcdphi_mean_p1[4][1][3] = 2.63414e-05;
		HI_emcdphi_mean_p1[5][0][0] = 5.04417e-06;
		HI_emcdphi_mean_p1[5][0][1] = -2.56873e-05;
		HI_emcdphi_mean_p1[5][0][2] = 5.84768e-05;
		HI_emcdphi_mean_p1[5][0][3] = -3.63218e-05;
		HI_emcdphi_mean_p1[5][1][0] = -1.91235e-07;
		HI_emcdphi_mean_p1[5][1][1] = 1.3973e-05;
		HI_emcdphi_mean_p1[5][1][2] = -2.76604e-05;
		HI_emcdphi_mean_p1[5][1][3] = 1.49712e-05;
		HI_emcdphi_mean_p1[6][0][0] = -1.27034e-06;
		HI_emcdphi_mean_p1[6][0][1] = -1.04183e-05;
		HI_emcdphi_mean_p1[6][0][2] = 3.92736e-05;
		HI_emcdphi_mean_p1[6][0][3] = -2.77653e-05;
		HI_emcdphi_mean_p1[6][1][0] = 6.60369e-07;
		HI_emcdphi_mean_p1[6][1][1] = -1.13271e-05;
		HI_emcdphi_mean_p1[6][1][2] = 2.33108e-05;
		HI_emcdphi_mean_p1[6][1][3] = -1.56131e-05;
		HI_emcdphi_mean_p1[7][0][0] = -1.17682e-05;
		HI_emcdphi_mean_p1[7][0][1] = 4.75825e-05;
		HI_emcdphi_mean_p1[7][0][2] = -7.72826e-05;
		HI_emcdphi_mean_p1[7][0][3] = 4.11759e-05;
		HI_emcdphi_mean_p1[7][1][0] = -1.00401e-07;
		HI_emcdphi_mean_p1[7][1][1] = -2.04684e-05;
		HI_emcdphi_mean_p1[7][1][2] = 2.22975e-05;
		HI_emcdphi_mean_p1[7][1][3] = -7.12987e-06;
		HI_emcdphi_mean_p2[0][0][0] = -1.4228e-07;
		HI_emcdphi_mean_p2[0][0][1] = 7.10513e-07;
		HI_emcdphi_mean_p2[0][0][2] = -9.79171e-07;
		HI_emcdphi_mean_p2[0][0][3] = 6.39688e-07;
		HI_emcdphi_mean_p2[0][1][0] = 9.35716e-08;
		HI_emcdphi_mean_p2[0][1][1] = -8.168e-07;
		HI_emcdphi_mean_p2[0][1][2] = 1.44594e-06;
		HI_emcdphi_mean_p2[0][1][3] = -9.72073e-07;
		HI_emcdphi_mean_p2[1][0][0] = -7.08966e-08;
		HI_emcdphi_mean_p2[1][0][1] = -6.94861e-08;
		HI_emcdphi_mean_p2[1][0][2] = 4.47598e-07;
		HI_emcdphi_mean_p2[1][0][3] = -1.38008e-07;
		HI_emcdphi_mean_p2[1][1][0] = -1.53825e-07;
		HI_emcdphi_mean_p2[1][1][1] = 4.29457e-07;
		HI_emcdphi_mean_p2[1][1][2] = -1.10482e-06;
		HI_emcdphi_mean_p2[1][1][3] = 5.20905e-07;
		HI_emcdphi_mean_p2[2][0][0] = -9.56356e-08;
		HI_emcdphi_mean_p2[2][0][1] = 9.33635e-08;
		HI_emcdphi_mean_p2[2][0][2] = 2.28818e-07;
		HI_emcdphi_mean_p2[2][0][3] = -6.4914e-08;
		HI_emcdphi_mean_p2[2][1][0] = -1.11813e-07;
		HI_emcdphi_mean_p2[2][1][1] = 5.51332e-08;
		HI_emcdphi_mean_p2[2][1][2] = -3.28184e-07;
		HI_emcdphi_mean_p2[2][1][3] = 3.6307e-08;
		HI_emcdphi_mean_p2[3][0][0] = -4.13241e-08;
		HI_emcdphi_mean_p2[3][0][1] = -1.75456e-08;
		HI_emcdphi_mean_p2[3][0][2] = 4.28045e-07;
		HI_emcdphi_mean_p2[3][0][3] = -1.51108e-07;
		HI_emcdphi_mean_p2[3][1][0] = -1.41127e-07;
		HI_emcdphi_mean_p2[3][1][1] = 4.53538e-07;
		HI_emcdphi_mean_p2[3][1][2] = -9.77054e-07;
		HI_emcdphi_mean_p2[3][1][3] = 3.70089e-07;
		HI_emcdphi_mean_p2[4][0][0] = 1.156e-07;
		HI_emcdphi_mean_p2[4][0][1] = -3.57206e-07;
		HI_emcdphi_mean_p2[4][0][2] = 9.00432e-07;
		HI_emcdphi_mean_p2[4][0][3] = -4.12608e-07;
		HI_emcdphi_mean_p2[4][1][0] = 1.982e-08;
		HI_emcdphi_mean_p2[4][1][1] = 1.35216e-07;
		HI_emcdphi_mean_p2[4][1][2] = -6.46545e-07;
		HI_emcdphi_mean_p2[4][1][3] = 2.95572e-07;
		HI_emcdphi_mean_p2[5][0][0] = 4.2629e-08;
		HI_emcdphi_mean_p2[5][0][1] = 1.44903e-07;
		HI_emcdphi_mean_p2[5][0][2] = 2.89927e-08;
		HI_emcdphi_mean_p2[5][0][3] = 8.75751e-08;
		HI_emcdphi_mean_p2[5][1][0] = -1.16489e-08;
		HI_emcdphi_mean_p2[5][1][1] = 3.10247e-07;
		HI_emcdphi_mean_p2[5][1][2] = -9.98087e-07;
		HI_emcdphi_mean_p2[5][1][3] = 4.93175e-07;
		HI_emcdphi_mean_p2[6][0][0] = -2.08363e-08;
		HI_emcdphi_mean_p2[6][0][1] = 4.73647e-08;
		HI_emcdphi_mean_p2[6][0][2] = 3.36035e-07;
		HI_emcdphi_mean_p2[6][0][3] = -1.11434e-07;
		HI_emcdphi_mean_p2[6][1][0] = -1.83525e-07;
		HI_emcdphi_mean_p2[6][1][1] = 6.46352e-07;
		HI_emcdphi_mean_p2[6][1][2] = -1.36804e-06;
		HI_emcdphi_mean_p2[6][1][3] = 6.65788e-07;
		HI_emcdphi_mean_p2[7][0][0] = -4.75713e-08;
		HI_emcdphi_mean_p2[7][0][1] = 3.85488e-07;
		HI_emcdphi_mean_p2[7][0][2] = -3.91322e-07;
		HI_emcdphi_mean_p2[7][0][3] = 3.05792e-07;
		HI_emcdphi_mean_p2[7][1][0] = -4.57101e-08;
		HI_emcdphi_mean_p2[7][1][1] = 2.07447e-07;
		HI_emcdphi_mean_p2[7][1][2] = -6.13752e-07;
		HI_emcdphi_mean_p2[7][1][3] = 2.72595e-07;

		int ichargebin = 0;
		if (charge==1) ichargebin = 1;
		double p0 = LO_emcdphi_mean_p0[sect][ichargebin][0]+LO_emcdphi_mean_p0[sect][ichargebin][1]/pt+LO_emcdphi_mean_p0[sect][ichargebin][2]/(pt*pt)+LO_emcdphi_mean_p0[sect][ichargebin][3]/(pt*pt*pt);
		double p1 = LO_emcdphi_mean_p1[sect][ichargebin][0]+LO_emcdphi_mean_p1[sect][ichargebin][1]/pt+LO_emcdphi_mean_p1[sect][ichargebin][2]/(pt*pt)+LO_emcdphi_mean_p1[sect][ichargebin][3]/(pt*pt*pt);
		double p2 = LO_emcdphi_mean_p2[sect][ichargebin][0]+LO_emcdphi_mean_p2[sect][ichargebin][1]/pt+LO_emcdphi_mean_p2[sect][ichargebin][2]/(pt*pt)+LO_emcdphi_mean_p2[sect][ichargebin][3]/(pt*pt*pt);

		if (pt>=1)
		{
			p0 = HI_emcdphi_mean_p0[sect][ichargebin][0]+HI_emcdphi_mean_p0[sect][ichargebin][1]/pt+HI_emcdphi_mean_p0[sect][ichargebin][2]/(pt*pt)+HI_emcdphi_mean_p0[sect][ichargebin][3]/(pt*pt*pt);
			p1 = HI_emcdphi_mean_p1[sect][ichargebin][0]+HI_emcdphi_mean_p1[sect][ichargebin][1]/pt+HI_emcdphi_mean_p1[sect][ichargebin][2]/(pt*pt)+HI_emcdphi_mean_p1[sect][ichargebin][3]/(pt*pt*pt);
			p2 = HI_emcdphi_mean_p2[sect][ichargebin][0]+HI_emcdphi_mean_p2[sect][ichargebin][1]/pt+HI_emcdphi_mean_p2[sect][ichargebin][2]/(pt*pt)+HI_emcdphi_mean_p2[sect][ichargebin][3]/(pt*pt*pt);
		}

		return p0+p1*zed+p2*zed*zed;
	}

	double Run14AuAuCut::get_emcdphi_sigma_data(int charge, int sect, double zed, double pt)//get emcdphi sigma
	{ // should match the master recalibrator
		if (sect<0 || sect>7) return -9999;

		double LO_emcdphi_sigma_p0[8][2][4] = {0};
		double LO_emcdphi_sigma_p1[8][2][4] = {0};
		double HI_emcdphi_sigma_p0[8][2][4] = {0};
		double HI_emcdphi_sigma_p1[8][2][4] = {0};
		LO_emcdphi_sigma_p0[0][0][0] = 0.00183125;
		LO_emcdphi_sigma_p0[0][0][1] = 0.000509301;
		LO_emcdphi_sigma_p0[0][0][2] = 0.000386627;
		LO_emcdphi_sigma_p0[0][0][3] = -5.30441e-05;
		LO_emcdphi_sigma_p0[0][1][0] = 0.000768118;
		LO_emcdphi_sigma_p0[0][1][1] = 0.00169343;
		LO_emcdphi_sigma_p0[0][1][2] = -4.90139e-05;
		LO_emcdphi_sigma_p0[0][1][3] = 5.63694e-07;
		LO_emcdphi_sigma_p0[1][0][0] = 0.000266315;
		LO_emcdphi_sigma_p0[1][0][1] = 0.00314476;
		LO_emcdphi_sigma_p0[1][0][2] = -0.00080026;
		LO_emcdphi_sigma_p0[1][0][3] = 0.000110336;
		LO_emcdphi_sigma_p0[1][1][0] = -0.000803865;
		LO_emcdphi_sigma_p0[1][1][1] = 0.00428248;
		LO_emcdphi_sigma_p0[1][1][2] = -0.00106492;
		LO_emcdphi_sigma_p0[1][1][3] = 0.000128154;
		LO_emcdphi_sigma_p0[2][0][0] = 0.00195671;
		LO_emcdphi_sigma_p0[2][0][1] = 0.000491186;
		LO_emcdphi_sigma_p0[2][0][2] = 0.000167948;
		LO_emcdphi_sigma_p0[2][0][3] = 1.09957e-05;
		LO_emcdphi_sigma_p0[2][1][0] = 0.000572961;
		LO_emcdphi_sigma_p0[2][1][1] = 0.00206213;
		LO_emcdphi_sigma_p0[2][1][2] = -0.000240522;
		LO_emcdphi_sigma_p0[2][1][3] = 2.69279e-05;
		LO_emcdphi_sigma_p0[3][0][0] = 0.00388243;
		LO_emcdphi_sigma_p0[3][0][1] = -0.00300548;
		LO_emcdphi_sigma_p0[3][0][2] = 0.00204664;
		LO_emcdphi_sigma_p0[3][0][3] = -0.000263899;
		LO_emcdphi_sigma_p0[3][1][0] = 0.00151021;
		LO_emcdphi_sigma_p0[3][1][1] = 0.000752395;
		LO_emcdphi_sigma_p0[3][1][2] = 0.000152659;
		LO_emcdphi_sigma_p0[3][1][3] = -9.47838e-06;
		LO_emcdphi_sigma_p0[4][0][0] = 0.000652087;
		LO_emcdphi_sigma_p0[4][0][1] = 0.00152297;
		LO_emcdphi_sigma_p0[4][0][2] = -6.09777e-05;
		LO_emcdphi_sigma_p0[4][0][3] = 8.27676e-06;
		LO_emcdphi_sigma_p0[4][1][0] = 0.00168204;
		LO_emcdphi_sigma_p0[4][1][1] = -0.000309584;
		LO_emcdphi_sigma_p0[4][1][2] = 0.000930734;
		LO_emcdphi_sigma_p0[4][1][3] = -0.000127288;
		LO_emcdphi_sigma_p0[5][0][0] = 0.000867333;
		LO_emcdphi_sigma_p0[5][0][1] = 0.00140678;
		LO_emcdphi_sigma_p0[5][0][2] = -8.77993e-05;
		LO_emcdphi_sigma_p0[5][0][3] = 1.71127e-05;
		LO_emcdphi_sigma_p0[5][1][0] = 0.00035603;
		LO_emcdphi_sigma_p0[5][1][1] = 0.00207877;
		LO_emcdphi_sigma_p0[5][1][2] = -0.00037843;
		LO_emcdphi_sigma_p0[5][1][3] = 6.58281e-05;
		LO_emcdphi_sigma_p0[6][0][0] = 0.000392982;
		LO_emcdphi_sigma_p0[6][0][1] = 0.00225463;
		LO_emcdphi_sigma_p0[6][0][2] = -0.000410374;
		LO_emcdphi_sigma_p0[6][0][3] = 6.58427e-05;
		LO_emcdphi_sigma_p0[6][1][0] = 0.000500467;
		LO_emcdphi_sigma_p0[6][1][1] = 0.00235897;
		LO_emcdphi_sigma_p0[6][1][2] = -0.000534187;
		LO_emcdphi_sigma_p0[6][1][3] = 8.69694e-05;
		LO_emcdphi_sigma_p0[7][0][0] = 0.000236027;
		LO_emcdphi_sigma_p0[7][0][1] = 0.00257709;
		LO_emcdphi_sigma_p0[7][0][2] = -0.000424834;
		LO_emcdphi_sigma_p0[7][0][3] = 5.00133e-05;
		LO_emcdphi_sigma_p0[7][1][0] = -0.000102479;
		LO_emcdphi_sigma_p0[7][1][1] = 0.00317568;
		LO_emcdphi_sigma_p0[7][1][2] = -0.000805352;
		LO_emcdphi_sigma_p0[7][1][3] = 0.000108799;
		LO_emcdphi_sigma_p1[0][0][0] = -2.18972e-07;
		LO_emcdphi_sigma_p1[0][0][1] = 4.10165e-07;
		LO_emcdphi_sigma_p1[0][0][2] = -2.26688e-07;
		LO_emcdphi_sigma_p1[0][0][3] = 4.30509e-08;
		LO_emcdphi_sigma_p1[0][1][0] = 1.26427e-07;
		LO_emcdphi_sigma_p1[0][1][1] = -5.0486e-08;
		LO_emcdphi_sigma_p1[0][1][2] = -3.51378e-08;
		LO_emcdphi_sigma_p1[0][1][3] = 1.74826e-08;
		LO_emcdphi_sigma_p1[1][0][0] = -3.08374e-08;
		LO_emcdphi_sigma_p1[1][0][1] = 1.02392e-07;
		LO_emcdphi_sigma_p1[1][0][2] = -9.92823e-08;
		LO_emcdphi_sigma_p1[1][0][3] = 2.75343e-08;
		LO_emcdphi_sigma_p1[1][1][0] = 1.12462e-07;
		LO_emcdphi_sigma_p1[1][1][1] = -1.19368e-07;
		LO_emcdphi_sigma_p1[1][1][2] = 3.23779e-09;
		LO_emcdphi_sigma_p1[1][1][3] = 1.39864e-08;
		LO_emcdphi_sigma_p1[2][0][0] = -1.3067e-07;
		LO_emcdphi_sigma_p1[2][0][1] = 1.69564e-07;
		LO_emcdphi_sigma_p1[2][0][2] = -9.31792e-08;
		LO_emcdphi_sigma_p1[2][0][3] = 2.2688e-08;
		LO_emcdphi_sigma_p1[2][1][0] = -1.41932e-07;
		LO_emcdphi_sigma_p1[2][1][1] = 2.30155e-07;
		LO_emcdphi_sigma_p1[2][1][2] = -1.26232e-07;
		LO_emcdphi_sigma_p1[2][1][3] = 2.81486e-08;
		LO_emcdphi_sigma_p1[3][0][0] = -4.10855e-07;
		LO_emcdphi_sigma_p1[3][0][1] = 5.89985e-07;
		LO_emcdphi_sigma_p1[3][0][2] = -2.74902e-07;
		LO_emcdphi_sigma_p1[3][0][3] = 4.30246e-08;
		LO_emcdphi_sigma_p1[3][1][0] = -1.49681e-07;
		LO_emcdphi_sigma_p1[3][1][1] = 2.48599e-07;
		LO_emcdphi_sigma_p1[3][1][2] = -1.40755e-07;
		LO_emcdphi_sigma_p1[3][1][3] = 3.08124e-08;
		LO_emcdphi_sigma_p1[4][0][0] = -9.83499e-08;
		LO_emcdphi_sigma_p1[4][0][1] = 1.86062e-07;
		LO_emcdphi_sigma_p1[4][0][2] = -1.31767e-07;
		LO_emcdphi_sigma_p1[4][0][3] = 3.10901e-08;
		LO_emcdphi_sigma_p1[4][1][0] = -8.5816e-08;
		LO_emcdphi_sigma_p1[4][1][1] = 1.72104e-07;
		LO_emcdphi_sigma_p1[4][1][2] = -1.10851e-07;
		LO_emcdphi_sigma_p1[4][1][3] = 2.40313e-08;
		LO_emcdphi_sigma_p1[5][0][0] = -1.15911e-07;
		LO_emcdphi_sigma_p1[5][0][1] = 1.85914e-07;
		LO_emcdphi_sigma_p1[5][0][2] = -1.19009e-07;
		LO_emcdphi_sigma_p1[5][0][3] = 2.89345e-08;
		LO_emcdphi_sigma_p1[5][1][0] = -4.43233e-09;
		LO_emcdphi_sigma_p1[5][1][1] = 4.61655e-08;
		LO_emcdphi_sigma_p1[5][1][2] = -5.66953e-08;
		LO_emcdphi_sigma_p1[5][1][3] = 1.88873e-08;
		LO_emcdphi_sigma_p1[6][0][0] = -7.894e-08;
		LO_emcdphi_sigma_p1[6][0][1] = 1.33565e-07;
		LO_emcdphi_sigma_p1[6][0][2] = -1.04215e-07;
		LO_emcdphi_sigma_p1[6][0][3] = 2.66602e-08;
		LO_emcdphi_sigma_p1[6][1][0] = -8.02661e-08;
		LO_emcdphi_sigma_p1[6][1][1] = 1.45305e-07;
		LO_emcdphi_sigma_p1[6][1][2] = -1.15775e-07;
		LO_emcdphi_sigma_p1[6][1][3] = 2.88539e-08;
		LO_emcdphi_sigma_p1[7][0][0] = 1.24491e-07;
		LO_emcdphi_sigma_p1[7][0][1] = -2.18677e-07;
		LO_emcdphi_sigma_p1[7][0][2] = 6.13278e-08;
		LO_emcdphi_sigma_p1[7][0][3] = 1.99693e-09;
		LO_emcdphi_sigma_p1[7][1][0] = -5.7703e-08;
		LO_emcdphi_sigma_p1[7][1][1] = 1.25766e-07;
		LO_emcdphi_sigma_p1[7][1][2] = -1.02178e-07;
		LO_emcdphi_sigma_p1[7][1][3] = 2.62738e-08;

		HI_emcdphi_sigma_p0[0][0][0] = 0.00118799;
		HI_emcdphi_sigma_p0[0][0][1] = 0.000909447;
		HI_emcdphi_sigma_p0[0][0][2] = 0.000538551;
		HI_emcdphi_sigma_p0[0][0][3] = -7.34364e-05;
		HI_emcdphi_sigma_p0[0][1][0] = 0.00157874;
		HI_emcdphi_sigma_p0[0][1][1] = -0.000802908;
		HI_emcdphi_sigma_p0[0][1][2] = 0.00299476;
		HI_emcdphi_sigma_p0[0][1][3] = -0.00131875;
		HI_emcdphi_sigma_p0[1][0][0] = 0.000860808;
		HI_emcdphi_sigma_p0[1][0][1] = 0.00319154;
		HI_emcdphi_sigma_p0[1][0][2] = -0.00373429;
		HI_emcdphi_sigma_p0[1][0][3] = 0.00256978;
		HI_emcdphi_sigma_p0[1][1][0] = 0.00107655;
		HI_emcdphi_sigma_p0[1][1][1] = 0.00165162;
		HI_emcdphi_sigma_p0[1][1][2] = -0.000539006;
		HI_emcdphi_sigma_p0[1][1][3] = 0.000416806;
		HI_emcdphi_sigma_p0[2][0][0] = 0.000949597;
		HI_emcdphi_sigma_p0[2][0][1] = 0.00208217;
		HI_emcdphi_sigma_p0[2][0][2] = -0.00150543;
		HI_emcdphi_sigma_p0[2][0][3] = 0.00122955;
		HI_emcdphi_sigma_p0[2][1][0] = 0.00113582;
		HI_emcdphi_sigma_p0[2][1][1] = 0.00100871;
		HI_emcdphi_sigma_p0[2][1][2] = 0.000455125;
		HI_emcdphi_sigma_p0[2][1][3] = -1.95926e-06;
		HI_emcdphi_sigma_p0[3][0][0] = 0.000975543;
		HI_emcdphi_sigma_p0[3][0][1] = 0.00222811;
		HI_emcdphi_sigma_p0[3][0][2] = -0.0020734;
		HI_emcdphi_sigma_p0[3][0][3] = 0.00153041;
		HI_emcdphi_sigma_p0[3][1][0] = 0.00136153;
		HI_emcdphi_sigma_p0[3][1][1] = 0.000190724;
		HI_emcdphi_sigma_p0[3][1][2] = 0.00126962;
		HI_emcdphi_sigma_p0[3][1][3] = -0.000436209;
		HI_emcdphi_sigma_p0[4][0][0] = 0.000977864;
		HI_emcdphi_sigma_p0[4][0][1] = 0.00089351;
		HI_emcdphi_sigma_p0[4][0][2] = 0.000437876;
		HI_emcdphi_sigma_p0[4][0][3] = -0.000134009;
		HI_emcdphi_sigma_p0[4][1][0] = 0.000910718;
		HI_emcdphi_sigma_p0[4][1][1] = 0.00149825;
		HI_emcdphi_sigma_p0[4][1][2] = -0.000852786;
		HI_emcdphi_sigma_p0[4][1][3] = 0.000627319;
		HI_emcdphi_sigma_p0[5][0][0] = 0.000924221;
		HI_emcdphi_sigma_p0[5][0][1] = 0.0013944;
		HI_emcdphi_sigma_p0[5][0][2] = -0.000785744;
		HI_emcdphi_sigma_p0[5][0][3] = 0.000702791;
		HI_emcdphi_sigma_p0[5][1][0] = 0.000739948;
		HI_emcdphi_sigma_p0[5][1][1] = 0.00247798;
		HI_emcdphi_sigma_p0[5][1][2] = -0.00229852;
		HI_emcdphi_sigma_p0[5][1][3] = 0.00121478;
		HI_emcdphi_sigma_p0[6][0][0] = 0.0010269;
		HI_emcdphi_sigma_p0[6][0][1] = 0.00154224;
		HI_emcdphi_sigma_p0[6][0][2] = -0.00129773;
		HI_emcdphi_sigma_p0[6][0][3] = 0.00114006;
		HI_emcdphi_sigma_p0[6][1][0] = 0.000857138;
		HI_emcdphi_sigma_p0[6][1][1] = 0.00254167;
		HI_emcdphi_sigma_p0[6][1][2] = -0.00216985;
		HI_emcdphi_sigma_p0[6][1][3] = 0.00138396;
		HI_emcdphi_sigma_p0[7][0][0] = 0.000852332;
		HI_emcdphi_sigma_p0[7][0][1] = 0.00343746;
		HI_emcdphi_sigma_p0[7][0][2] = -0.00446464;
		HI_emcdphi_sigma_p0[7][0][3] = 0.00289369;
		HI_emcdphi_sigma_p0[7][1][0] = 0.0011753;
		HI_emcdphi_sigma_p0[7][1][1] = 0.0016762;
		HI_emcdphi_sigma_p0[7][1][2] = -0.00160134;
		HI_emcdphi_sigma_p0[7][1][3] = 0.00119808;
		HI_emcdphi_sigma_p1[0][0][0] = -7.76991e-08;
		HI_emcdphi_sigma_p1[0][0][1] = 4.4112e-07;
		HI_emcdphi_sigma_p1[0][0][2] = -7.28402e-07;
		HI_emcdphi_sigma_p1[0][0][3] = 3.82394e-07;
		HI_emcdphi_sigma_p1[0][1][0] = -6.23505e-08;
		HI_emcdphi_sigma_p1[0][1][1] = 4.24018e-07;
		HI_emcdphi_sigma_p1[0][1][2] = -6.92847e-07;
		HI_emcdphi_sigma_p1[0][1][3] = 3.88664e-07;
		HI_emcdphi_sigma_p1[1][0][0] = 1.40741e-07;
		HI_emcdphi_sigma_p1[1][0][1] = -8.42453e-07;
		HI_emcdphi_sigma_p1[1][0][2] = 1.60115e-06;
		HI_emcdphi_sigma_p1[1][0][3] = -9.23921e-07;
		HI_emcdphi_sigma_p1[1][1][0] = 4.43113e-08;
		HI_emcdphi_sigma_p1[1][1][1] = -3.06849e-07;
		HI_emcdphi_sigma_p1[1][1][2] = 6.23245e-07;
		HI_emcdphi_sigma_p1[1][1][3] = -3.42744e-07;
		HI_emcdphi_sigma_p1[2][0][0] = 2.46443e-08;
		HI_emcdphi_sigma_p1[2][0][1] = -1.5983e-07;
		HI_emcdphi_sigma_p1[2][0][2] = 3.38029e-07;
		HI_emcdphi_sigma_p1[2][0][3] = -2.35864e-07;
		HI_emcdphi_sigma_p1[2][1][0] = 2.78497e-08;
		HI_emcdphi_sigma_p1[2][1][1] = -2.07594e-07;
		HI_emcdphi_sigma_p1[2][1][2] = 4.5839e-07;
		HI_emcdphi_sigma_p1[2][1][3] = -2.69919e-07;
		HI_emcdphi_sigma_p1[3][0][0] = 1.64125e-07;
		HI_emcdphi_sigma_p1[3][0][1] = -8.2354e-07;
		HI_emcdphi_sigma_p1[3][0][2] = 1.37575e-06;
		HI_emcdphi_sigma_p1[3][0][3] = -7.57068e-07;
		HI_emcdphi_sigma_p1[3][1][0] = 1.60883e-07;
		HI_emcdphi_sigma_p1[3][1][1] = -1.01812e-06;
		HI_emcdphi_sigma_p1[3][1][2] = 1.93532e-06;
		HI_emcdphi_sigma_p1[3][1][3] = -1.07587e-06;
		HI_emcdphi_sigma_p1[4][0][0] = -4.3984e-08;
		HI_emcdphi_sigma_p1[4][0][1] = 2.47127e-07;
		HI_emcdphi_sigma_p1[4][0][2] = -3.92788e-07;
		HI_emcdphi_sigma_p1[4][0][3] = 1.67172e-07;
		HI_emcdphi_sigma_p1[4][1][0] = -2.44866e-10;
		HI_emcdphi_sigma_p1[4][1][1] = -1.52172e-07;
		HI_emcdphi_sigma_p1[4][1][2] = 3.99452e-07;
		HI_emcdphi_sigma_p1[4][1][3] = -2.68635e-07;
		HI_emcdphi_sigma_p1[5][0][0] = 1.51239e-08;
		HI_emcdphi_sigma_p1[5][0][1] = -1.377e-07;
		HI_emcdphi_sigma_p1[5][0][2] = 2.80815e-07;
		HI_emcdphi_sigma_p1[5][0][3] = -1.77945e-07;
		HI_emcdphi_sigma_p1[5][1][0] = -2.13149e-08;
		HI_emcdphi_sigma_p1[5][1][1] = 1.18712e-07;
		HI_emcdphi_sigma_p1[5][1][2] = -2.53972e-07;
		HI_emcdphi_sigma_p1[5][1][3] = 1.77631e-07;
		HI_emcdphi_sigma_p1[6][0][0] = -7.71086e-08;
		HI_emcdphi_sigma_p1[6][0][1] = 3.43209e-07;
		HI_emcdphi_sigma_p1[6][0][2] = -4.9943e-07;
		HI_emcdphi_sigma_p1[6][0][3] = 2.16653e-07;
		HI_emcdphi_sigma_p1[6][1][0] = 1.00857e-07;
		HI_emcdphi_sigma_p1[6][1][1] = -5.454e-07;
		HI_emcdphi_sigma_p1[6][1][2] = 9.54637e-07;
		HI_emcdphi_sigma_p1[6][1][3] = -5.46309e-07;
		HI_emcdphi_sigma_p1[7][0][0] = -9.9899e-09;
		HI_emcdphi_sigma_p1[7][0][1] = -1.42078e-07;
		HI_emcdphi_sigma_p1[7][0][2] = 3.50313e-07;
		HI_emcdphi_sigma_p1[7][0][3] = -2.43917e-07;
		HI_emcdphi_sigma_p1[7][1][0] = -1.64073e-08;
		HI_emcdphi_sigma_p1[7][1][1] = 3.89979e-09;
		HI_emcdphi_sigma_p1[7][1][2] = 9.92536e-08;
		HI_emcdphi_sigma_p1[7][1][3] = -9.07684e-08;

		int ichargebin = 0;
		if (charge==1) ichargebin = 1;
		double p0 = LO_emcdphi_sigma_p0[sect][ichargebin][0]+LO_emcdphi_sigma_p0[sect][ichargebin][1]/pt+LO_emcdphi_sigma_p0[sect][ichargebin][2]/(pt*pt)+LO_emcdphi_sigma_p0[sect][ichargebin][3]/(pt*pt*pt);
		double p1 = LO_emcdphi_sigma_p1[sect][ichargebin][0]+LO_emcdphi_sigma_p1[sect][ichargebin][1]/pt+LO_emcdphi_sigma_p1[sect][ichargebin][2]/(pt*pt)+LO_emcdphi_sigma_p1[sect][ichargebin][3]/(pt*pt*pt);

		if (pt>=1)
		{
			p0 = HI_emcdphi_sigma_p0[sect][ichargebin][0]+HI_emcdphi_sigma_p0[sect][ichargebin][1]/pt+HI_emcdphi_sigma_p0[sect][ichargebin][2]/(pt*pt)+HI_emcdphi_sigma_p0[sect][ichargebin][3]/(pt*pt*pt);
			p1 = HI_emcdphi_sigma_p1[sect][ichargebin][0]+HI_emcdphi_sigma_p1[sect][ichargebin][1]/pt+HI_emcdphi_sigma_p1[sect][ichargebin][2]/(pt*pt)+HI_emcdphi_sigma_p1[sect][ichargebin][3]/(pt*pt*pt);
		}

		return p0+p1*zed*zed;
	}


	double Run14AuAuCut::get_emcdz_mean_data(int charge, int sect, double theta, double pt)//get <emcdz> 
	{ // should match the master recalibrator
		if (sect<0 || sect>7) return -9999;

		double LO_emcdz_mean_p0[8][2][4] = {0};
		double LO_emcdz_mean_p1[8][2][4] = {0};
		double LO_emcdz_mean_p2[8][2][4] = {0};
		double HI_emcdz_mean_p0[8][2][4] = {0};
		double HI_emcdz_mean_p1[8][2][4] = {0};
		double HI_emcdz_mean_p2[8][2][4] = {0};
		LO_emcdz_mean_p0[0][0][0] = 0.344976;
		LO_emcdz_mean_p0[0][0][1] = 0.152298;
		LO_emcdz_mean_p0[0][0][2] = -0.0767801;
		LO_emcdz_mean_p0[0][0][3] = 0.00757095;
		LO_emcdz_mean_p0[0][1][0] = 0.543582;
		LO_emcdz_mean_p0[0][1][1] = -0.0132069;
		LO_emcdz_mean_p0[0][1][2] = 0.0416628;
		LO_emcdz_mean_p0[0][1][3] = -0.00959312;
		LO_emcdz_mean_p0[1][0][0] = 0.382829;
		LO_emcdz_mean_p0[1][0][1] = -0.0910837;
		LO_emcdz_mean_p0[1][0][2] = 0.0376251;
		LO_emcdz_mean_p0[1][0][3] = -0.0075386;
		LO_emcdz_mean_p0[1][1][0] = 0.524017;
		LO_emcdz_mean_p0[1][1][1] = -0.28652;
		LO_emcdz_mean_p0[1][1][2] = 0.142254;
		LO_emcdz_mean_p0[1][1][3] = -0.0201681;
		LO_emcdz_mean_p0[2][0][0] = 0.635361;
		LO_emcdz_mean_p0[2][0][1] = -0.236011;
		LO_emcdz_mean_p0[2][0][2] = 0.123662;
		LO_emcdz_mean_p0[2][0][3] = -0.0191746;
		LO_emcdz_mean_p0[2][1][0] = 0.380171;
		LO_emcdz_mean_p0[2][1][1] = -0.0185499;
		LO_emcdz_mean_p0[2][1][2] = 0.00589227;
		LO_emcdz_mean_p0[2][1][3] = -0.000654215;
		LO_emcdz_mean_p0[3][0][0] = 0.173122;
		LO_emcdz_mean_p0[3][0][1] = 0.776856;
		LO_emcdz_mean_p0[3][0][2] = -0.315278;
		LO_emcdz_mean_p0[3][0][3] = 0.0350617;
		LO_emcdz_mean_p0[3][1][0] = 0.472292;
		LO_emcdz_mean_p0[3][1][1] = -0.0379717;
		LO_emcdz_mean_p0[3][1][2] = -0.0215914;
		LO_emcdz_mean_p0[3][1][3] = 0.000781042;
		LO_emcdz_mean_p0[4][0][0] = -0.0220116;
		LO_emcdz_mean_p0[4][0][1] = 0.532527;
		LO_emcdz_mean_p0[4][0][2] = -0.136654;
		LO_emcdz_mean_p0[4][0][3] = 0.00768446;
		LO_emcdz_mean_p0[4][1][0] = 0.134091;
		LO_emcdz_mean_p0[4][1][1] = 0.267947;
		LO_emcdz_mean_p0[4][1][2] = -0.15601;
		LO_emcdz_mean_p0[4][1][3] = 0.018507;
		LO_emcdz_mean_p0[5][0][0] = 0.495011;
		LO_emcdz_mean_p0[5][0][1] = -0.0549064;
		LO_emcdz_mean_p0[5][0][2] = 0.0245184;
		LO_emcdz_mean_p0[5][0][3] = -0.00387991;
		LO_emcdz_mean_p0[5][1][0] = 0.379003;
		LO_emcdz_mean_p0[5][1][1] = 0.0207989;
		LO_emcdz_mean_p0[5][1][2] = -0.0372864;
		LO_emcdz_mean_p0[5][1][3] = 0.00378842;
		LO_emcdz_mean_p0[6][0][0] = 0.398759;
		LO_emcdz_mean_p0[6][0][1] = 0.0687796;
		LO_emcdz_mean_p0[6][0][2] = -0.0406537;
		LO_emcdz_mean_p0[6][0][3] = 0.00154771;
		LO_emcdz_mean_p0[6][1][0] = 0.421283;
		LO_emcdz_mean_p0[6][1][1] = 0.014123;
		LO_emcdz_mean_p0[6][1][2] = -0.0560162;
		LO_emcdz_mean_p0[6][1][3] = 0.00419563;
		LO_emcdz_mean_p0[7][0][0] = 0.49329;
		LO_emcdz_mean_p0[7][0][1] = -0.239184;
		LO_emcdz_mean_p0[7][0][2] = 0.0573178;
		LO_emcdz_mean_p0[7][0][3] = -0.00639005;
		LO_emcdz_mean_p0[7][1][0] = 0.409797;
		LO_emcdz_mean_p0[7][1][1] = 0.0190236;
		LO_emcdz_mean_p0[7][1][2] = 0.00769014;
		LO_emcdz_mean_p0[7][1][3] = -0.00601923;
		LO_emcdz_mean_p1[0][0][0] = 0.617613;
		LO_emcdz_mean_p1[0][0][1] = -1.1567;
		LO_emcdz_mean_p1[0][0][2] = 1.18183;
		LO_emcdz_mean_p1[0][0][3] = -0.188539;
		LO_emcdz_mean_p1[0][1][0] = 0.650453;
		LO_emcdz_mean_p1[0][1][1] = -0.259287;
		LO_emcdz_mean_p1[0][1][2] = 1.34391;
		LO_emcdz_mean_p1[0][1][3] = -0.214699;
		LO_emcdz_mean_p1[1][0][0] = -0.497734;
		LO_emcdz_mean_p1[1][0][1] = 0.596911;
		LO_emcdz_mean_p1[1][0][2] = 0.410262;
		LO_emcdz_mean_p1[1][0][3] = -0.102353;
		LO_emcdz_mean_p1[1][1][0] = 1.3041;
		LO_emcdz_mean_p1[1][1][1] = -1.34459;
		LO_emcdz_mean_p1[1][1][2] = 1.55622;
		LO_emcdz_mean_p1[1][1][3] = -0.236125;
		LO_emcdz_mean_p1[2][0][0] = -1.23619;
		LO_emcdz_mean_p1[2][0][1] = 0.354468;
		LO_emcdz_mean_p1[2][0][2] = 0.434599;
		LO_emcdz_mean_p1[2][0][3] = -0.0733834;
		LO_emcdz_mean_p1[2][1][0] = -0.2421;
		LO_emcdz_mean_p1[2][1][1] = -0.683656;
		LO_emcdz_mean_p1[2][1][2] = 1.37797;
		LO_emcdz_mean_p1[2][1][3] = -0.228097;
		LO_emcdz_mean_p1[3][0][0] = -1.15177;
		LO_emcdz_mean_p1[3][0][1] = -2.46671;
		LO_emcdz_mean_p1[3][0][2] = 2.05211;
		LO_emcdz_mean_p1[3][0][3] = -0.300386;
		LO_emcdz_mean_p1[3][1][0] = -2.26384;
		LO_emcdz_mean_p1[3][1][1] = 0.0933599;
		LO_emcdz_mean_p1[3][1][2] = 1.04644;
		LO_emcdz_mean_p1[3][1][3] = -0.180613;
		LO_emcdz_mean_p1[4][0][0] = -2.20745;
		LO_emcdz_mean_p1[4][0][1] = -0.592775;
		LO_emcdz_mean_p1[4][0][2] = 1.51211;
		LO_emcdz_mean_p1[4][0][3] = -0.256948;
		LO_emcdz_mean_p1[4][1][0] = -0.181218;
		LO_emcdz_mean_p1[4][1][1] = -4.2068;
		LO_emcdz_mean_p1[4][1][2] = 3.03645;
		LO_emcdz_mean_p1[4][1][3] = -0.428463;
		LO_emcdz_mean_p1[5][0][0] = -0.284496;
		LO_emcdz_mean_p1[5][0][1] = -1.53003;
		LO_emcdz_mean_p1[5][0][2] = 1.69717;
		LO_emcdz_mean_p1[5][0][3] = -0.253759;
		LO_emcdz_mean_p1[5][1][0] = -1.14246;
		LO_emcdz_mean_p1[5][1][1] = -1.05673;
		LO_emcdz_mean_p1[5][1][2] = 1.18666;
		LO_emcdz_mean_p1[5][1][3] = -0.161445;
		LO_emcdz_mean_p1[6][0][0] = 2.13398;
		LO_emcdz_mean_p1[6][0][1] = -1.02475;
		LO_emcdz_mean_p1[6][0][2] = 1.98138;
		LO_emcdz_mean_p1[6][0][3] = -0.27389;
		LO_emcdz_mean_p1[6][1][0] = 2.2764;
		LO_emcdz_mean_p1[6][1][1] = -2.4177;
		LO_emcdz_mean_p1[6][1][2] = 2.52915;
		LO_emcdz_mean_p1[6][1][3] = -0.380195;
		LO_emcdz_mean_p1[7][0][0] = -1.40422;
		LO_emcdz_mean_p1[7][0][1] = 2.45841;
		LO_emcdz_mean_p1[7][0][2] = 0.573533;
		LO_emcdz_mean_p1[7][0][3] = -0.0725458;
		LO_emcdz_mean_p1[7][1][0] = 0.553414;
		LO_emcdz_mean_p1[7][1][1] = -1.55013;
		LO_emcdz_mean_p1[7][1][2] = 1.92974;
		LO_emcdz_mean_p1[7][1][3] = -0.280102;
		LO_emcdz_mean_p2[0][0][0] = -15.6852;
		LO_emcdz_mean_p2[0][0][1] = 20.2338;
		LO_emcdz_mean_p2[0][0][2] = -9.4187;
		LO_emcdz_mean_p2[0][0][3] = 0.545721;
		LO_emcdz_mean_p2[0][1][0] = -10.0915;
		LO_emcdz_mean_p2[0][1][1] = 9.39543;
		LO_emcdz_mean_p2[0][1][2] = -6.81663;
		LO_emcdz_mean_p2[0][1][3] = 0.544883;
		LO_emcdz_mean_p2[1][0][0] = -14.9238;
		LO_emcdz_mean_p2[1][0][1] = 26.0212;
		LO_emcdz_mean_p2[1][0][2] = -11.5148;
		LO_emcdz_mean_p2[1][0][3] = 0.757004;
		LO_emcdz_mean_p2[1][1][0] = -33.9495;
		LO_emcdz_mean_p2[1][1][1] = 53.9804;
		LO_emcdz_mean_p2[1][1][2] = -24.5811;
		LO_emcdz_mean_p2[1][1][3] = 2.52372;
		LO_emcdz_mean_p2[2][0][0] = -15.6677;
		LO_emcdz_mean_p2[2][0][1] = 23.7867;
		LO_emcdz_mean_p2[2][0][2] = -13.0077;
		LO_emcdz_mean_p2[2][0][3] = 1.3248;
		LO_emcdz_mean_p2[2][1][0] = -36.6765;
		LO_emcdz_mean_p2[2][1][1] = 51.5732;
		LO_emcdz_mean_p2[2][1][2] = -22.9113;
		LO_emcdz_mean_p2[2][1][3] = 2.29201;
		LO_emcdz_mean_p2[3][0][0] = -15.5927;
		LO_emcdz_mean_p2[3][0][1] = 20.8227;
		LO_emcdz_mean_p2[3][0][2] = -8.00684;
		LO_emcdz_mean_p2[3][0][3] = 0.358964;
		LO_emcdz_mean_p2[3][1][0] = -16.7735;
		LO_emcdz_mean_p2[3][1][1] = 26.4065;
		LO_emcdz_mean_p2[3][1][2] = -12.1271;
		LO_emcdz_mean_p2[3][1][3] = 0.868383;
		LO_emcdz_mean_p2[4][0][0] = -26.8785;
		LO_emcdz_mean_p2[4][0][1] = 44.6239;
		LO_emcdz_mean_p2[4][0][2] = -21.4074;
		LO_emcdz_mean_p2[4][0][3] = 2.19405;
		LO_emcdz_mean_p2[4][1][0] = -29.3282;
		LO_emcdz_mean_p2[4][1][1] = 42.0315;
		LO_emcdz_mean_p2[4][1][2] = -19.7445;
		LO_emcdz_mean_p2[4][1][3] = 2.07932;
		LO_emcdz_mean_p2[5][0][0] = -34.6888;
		LO_emcdz_mean_p2[5][0][1] = 48.8935;
		LO_emcdz_mean_p2[5][0][2] = -20.9719;
		LO_emcdz_mean_p2[5][0][3] = 1.99613;
		LO_emcdz_mean_p2[5][1][0] = -26.3488;
		LO_emcdz_mean_p2[5][1][1] = 41.4907;
		LO_emcdz_mean_p2[5][1][2] = -19.8286;
		LO_emcdz_mean_p2[5][1][3] = 2.04889;
		LO_emcdz_mean_p2[6][0][0] = -34.2683;
		LO_emcdz_mean_p2[6][0][1] = 54.3449;
		LO_emcdz_mean_p2[6][0][2] = -26.3295;
		LO_emcdz_mean_p2[6][0][3] = 2.85803;
		LO_emcdz_mean_p2[6][1][0] = -20.6709;
		LO_emcdz_mean_p2[6][1][1] = 39.5664;
		LO_emcdz_mean_p2[6][1][2] = -21.7192;
		LO_emcdz_mean_p2[6][1][3] = 2.41189;
		LO_emcdz_mean_p2[7][0][0] = 6.01975;
		LO_emcdz_mean_p2[7][0][1] = -2.17807;
		LO_emcdz_mean_p2[7][0][2] = -3.36579;
		LO_emcdz_mean_p2[7][0][3] = 0.130348;
		LO_emcdz_mean_p2[7][1][0] = -14.2778;
		LO_emcdz_mean_p2[7][1][1] = 27.7246;
		LO_emcdz_mean_p2[7][1][2] = -13.2404;
		LO_emcdz_mean_p2[7][1][3] = 1.07708;

		HI_emcdz_mean_p0[0][0][0] = 0.502371;
		HI_emcdz_mean_p0[0][0][1] = 0.00602037;
		HI_emcdz_mean_p0[0][0][2] = -0.126702;
		HI_emcdz_mean_p0[0][0][3] = 0.0545719;
		HI_emcdz_mean_p0[0][1][0] = 0.544292;
		HI_emcdz_mean_p0[0][1][1] = 0.0223557;
		HI_emcdz_mean_p0[0][1][2] = -0.0464603;
		HI_emcdz_mean_p0[0][1][3] = 0.0513279;
		HI_emcdz_mean_p0[1][0][0] = 0.338756;
		HI_emcdz_mean_p0[1][0][1] = 0.104494;
		HI_emcdz_mean_p0[1][0][2] = -0.286263;
		HI_emcdz_mean_p0[1][0][3] = 0.168537;
		HI_emcdz_mean_p0[1][1][0] = 0.331927;
		HI_emcdz_mean_p0[1][1][1] = 0.177225;
		HI_emcdz_mean_p0[1][1][2] = -0.465992;
		HI_emcdz_mean_p0[1][1][3] = 0.316787;
		HI_emcdz_mean_p0[2][0][0] = 0.462698;
		HI_emcdz_mean_p0[2][0][1] = 0.103713;
		HI_emcdz_mean_p0[2][0][2] = -0.199996;
		HI_emcdz_mean_p0[2][0][3] = 0.135753;
		HI_emcdz_mean_p0[2][1][0] = 0.378854;
		HI_emcdz_mean_p0[2][1][1] = 0.315592;
		HI_emcdz_mean_p0[2][1][2] = -0.725445;
		HI_emcdz_mean_p0[2][1][3] = 0.413359;
		HI_emcdz_mean_p0[3][0][0] = 0.577363;
		HI_emcdz_mean_p0[3][0][1] = 0.227852;
		HI_emcdz_mean_p0[3][0][2] = -0.277473;
		HI_emcdz_mean_p0[3][0][3] = 0.165995;
		HI_emcdz_mean_p0[3][1][0] = 0.50099;
		HI_emcdz_mean_p0[3][1][1] = 0.0708256;
		HI_emcdz_mean_p0[3][1][2] = -0.247027;
		HI_emcdz_mean_p0[3][1][3] = 0.0884104;
		HI_emcdz_mean_p0[4][0][0] = 0.316302;
		HI_emcdz_mean_p0[4][0][1] = -0.236902;
		HI_emcdz_mean_p0[4][0][2] = 0.601513;
		HI_emcdz_mean_p0[4][0][3] = -0.291345;
		HI_emcdz_mean_p0[4][1][0] = 0.217685;
		HI_emcdz_mean_p0[4][1][1] = 0.197075;
		HI_emcdz_mean_p0[4][1][2] = -0.359742;
		HI_emcdz_mean_p0[4][1][3] = 0.20282;
		HI_emcdz_mean_p0[5][0][0] = 0.462757;
		HI_emcdz_mean_p0[5][0][1] = -0.182295;
		HI_emcdz_mean_p0[5][0][2] = 0.324312;
		HI_emcdz_mean_p0[5][0][3] = -0.160034;
		HI_emcdz_mean_p0[5][1][0] = 0.468537;
		HI_emcdz_mean_p0[5][1][1] = -0.258135;
		HI_emcdz_mean_p0[5][1][2] = 0.344037;
		HI_emcdz_mean_p0[5][1][3] = -0.18709;
		HI_emcdz_mean_p0[6][0][0] = 0.413508;
		HI_emcdz_mean_p0[6][0][1] = 0.250291;
		HI_emcdz_mean_p0[6][0][2] = -0.526938;
		HI_emcdz_mean_p0[6][0][3] = 0.29573;
		HI_emcdz_mean_p0[6][1][0] = 0.388333;
		HI_emcdz_mean_p0[6][1][1] = 0.135623;
		HI_emcdz_mean_p0[6][1][2] = -0.175993;
		HI_emcdz_mean_p0[6][1][3] = 0.0187132;
		HI_emcdz_mean_p0[7][0][0] = 0.366447;
		HI_emcdz_mean_p0[7][0][1] = 0.257669;
		HI_emcdz_mean_p0[7][0][2] = -0.650447;
		HI_emcdz_mean_p0[7][0][3] = 0.34665;
		HI_emcdz_mean_p0[7][1][0] = 0.420651;
		HI_emcdz_mean_p0[7][1][1] = -0.011037;
		HI_emcdz_mean_p0[7][1][2] = 0.107244;
		HI_emcdz_mean_p0[7][1][3] = -0.080813;
		HI_emcdz_mean_p1[0][0][0] = -1.5508;
		HI_emcdz_mean_p1[0][0][1] = -3.15796;
		HI_emcdz_mean_p1[0][0][2] = 15.8211;
		HI_emcdz_mean_p1[0][0][3] = -11.0321;
		HI_emcdz_mean_p1[0][1][0] = -1.46817;
		HI_emcdz_mean_p1[0][1][1] = -2.44643;
		HI_emcdz_mean_p1[0][1][2] = 16.4841;
		HI_emcdz_mean_p1[0][1][3] = -11.3408;
		HI_emcdz_mean_p1[1][0][0] = -1.20916;
		HI_emcdz_mean_p1[1][0][1] = -3.04418;
		HI_emcdz_mean_p1[1][0][2] = 15.2537;
		HI_emcdz_mean_p1[1][0][3] = -10.739;
		HI_emcdz_mean_p1[1][1][0] = -1.32482;
		HI_emcdz_mean_p1[1][1][1] = -1.71439;
		HI_emcdz_mean_p1[1][1][2] = 13.3474;
		HI_emcdz_mean_p1[1][1][3] = -9.32465;
		HI_emcdz_mean_p1[2][0][0] = -3.43024;
		HI_emcdz_mean_p1[2][0][1] = 2.69289;
		HI_emcdz_mean_p1[2][0][2] = 4.63203;
		HI_emcdz_mean_p1[2][0][3] = -4.4947;
		HI_emcdz_mean_p1[2][1][0] = -2.58787;
		HI_emcdz_mean_p1[2][1][1] = -1.58562;
		HI_emcdz_mean_p1[2][1][2] = 13.6837;
		HI_emcdz_mean_p1[2][1][3] = -9.67978;
		HI_emcdz_mean_p1[3][0][0] = -4.33844;
		HI_emcdz_mean_p1[3][0][1] = -1.12091;
		HI_emcdz_mean_p1[3][0][2] = 12.19;
		HI_emcdz_mean_p1[3][0][3] = -8.92323;
		HI_emcdz_mean_p1[3][1][0] = -3.28234;
		HI_emcdz_mean_p1[3][1][1] = -6.29704;
		HI_emcdz_mean_p1[3][1][2] = 22.1745;
		HI_emcdz_mean_p1[3][1][3] = -14.2786;
		HI_emcdz_mean_p1[4][0][0] = -4.44313;
		HI_emcdz_mean_p1[4][0][1] = -2.13661;
		HI_emcdz_mean_p1[4][0][2] = 15.5297;
		HI_emcdz_mean_p1[4][0][3] = -10.7829;
		HI_emcdz_mean_p1[4][1][0] = -4.21441;
		HI_emcdz_mean_p1[4][1][1] = -2.53327;
		HI_emcdz_mean_p1[4][1][2] = 14.1481;
		HI_emcdz_mean_p1[4][1][3] = -9.59025;
		HI_emcdz_mean_p1[5][0][0] = -3.68558;
		HI_emcdz_mean_p1[5][0][1] = -0.734269;
		HI_emcdz_mean_p1[5][0][2] = 12.742;
		HI_emcdz_mean_p1[5][0][3] = -9.15487;
		HI_emcdz_mean_p1[5][1][0] = -3.4087;
		HI_emcdz_mean_p1[5][1][1] = -3.07444;
		HI_emcdz_mean_p1[5][1][2] = 16.1608;
		HI_emcdz_mean_p1[5][1][3] = -11.1555;
		HI_emcdz_mean_p1[6][0][0] = -0.428367;
		HI_emcdz_mean_p1[6][0][1] = -4.00914;
		HI_emcdz_mean_p1[6][0][2] = 19.9534;
		HI_emcdz_mean_p1[6][0][3] = -13.102;
		HI_emcdz_mean_p1[6][1][0] = -1.52388;
		HI_emcdz_mean_p1[6][1][1] = 0.732521;
		HI_emcdz_mean_p1[6][1][2] = 10.563;
		HI_emcdz_mean_p1[6][1][3] = -8.14807;
		HI_emcdz_mean_p1[7][0][0] = -2.15248;
		HI_emcdz_mean_p1[7][0][1] = -2.39044;
		HI_emcdz_mean_p1[7][0][2] = 16.5608;
		HI_emcdz_mean_p1[7][0][3] = -10.655;
		HI_emcdz_mean_p1[7][1][0] = -2.06687;
		HI_emcdz_mean_p1[7][1][1] = -4.88557;
		HI_emcdz_mean_p1[7][1][2] = 19.4579;
		HI_emcdz_mean_p1[7][1][3] = -12.4145;
		HI_emcdz_mean_p2[0][0][0] = -3.1872;
		HI_emcdz_mean_p2[0][0][1] = -42.7664;
		HI_emcdz_mean_p2[0][0][2] = 101.666;
		HI_emcdz_mean_p2[0][0][3] = -60.4478;
		HI_emcdz_mean_p2[0][1][0] = -1.77844;
		HI_emcdz_mean_p2[0][1][1] = -54.0007;
		HI_emcdz_mean_p2[0][1][2] = 113.937;
		HI_emcdz_mean_p2[0][1][3] = -67.0105;
		HI_emcdz_mean_p2[1][0][0] = 3.37397;
		HI_emcdz_mean_p2[1][0][1] = -61.4033;
		HI_emcdz_mean_p2[1][0][2] = 136.913;
		HI_emcdz_mean_p2[1][0][3] = -80.2344;
		HI_emcdz_mean_p2[1][1][0] = 1.74671;
		HI_emcdz_mean_p2[1][1][1] = -58.3844;
		HI_emcdz_mean_p2[1][1][2] = 137.987;
		HI_emcdz_mean_p2[1][1][3] = -82.6065;
		HI_emcdz_mean_p2[2][0][0] = 0.357874;
		HI_emcdz_mean_p2[2][0][1] = -73.6128;
		HI_emcdz_mean_p2[2][0][2] = 173.95;
		HI_emcdz_mean_p2[2][0][3] = -107.389;
		HI_emcdz_mean_p2[2][1][0] = -0.534267;
		HI_emcdz_mean_p2[2][1][1] = -63.346;
		HI_emcdz_mean_p2[2][1][2] = 141.725;
		HI_emcdz_mean_p2[2][1][3] = -81.9143;
		HI_emcdz_mean_p2[3][0][0] = 6.14444;
		HI_emcdz_mean_p2[3][0][1] = -79.5872;
		HI_emcdz_mean_p2[3][0][2] = 163.301;
		HI_emcdz_mean_p2[3][0][3] = -92.6691;
		HI_emcdz_mean_p2[3][1][0] = -2.62196;
		HI_emcdz_mean_p2[3][1][1] = -35.3697;
		HI_emcdz_mean_p2[3][1][2] = 90.9638;
		HI_emcdz_mean_p2[3][1][3] = -54.9427;
		HI_emcdz_mean_p2[4][0][0] = 3.93001;
		HI_emcdz_mean_p2[4][0][1] = -59.7951;
		HI_emcdz_mean_p2[4][0][2] = 129.959;
		HI_emcdz_mean_p2[4][0][3] = -75.2597;
		HI_emcdz_mean_p2[4][1][0] = -2.42019;
		HI_emcdz_mean_p2[4][1][1] = -35.5989;
		HI_emcdz_mean_p2[4][1][2] = 97.4818;
		HI_emcdz_mean_p2[4][1][3] = -63.4753;
		HI_emcdz_mean_p2[5][0][0] = 5.30972;
		HI_emcdz_mean_p2[5][0][1] = -82.5725;
		HI_emcdz_mean_p2[5][0][2] = 175.448;
		HI_emcdz_mean_p2[5][0][3] = -101.405;
		HI_emcdz_mean_p2[5][1][0] = -0.481052;
		HI_emcdz_mean_p2[5][1][1] = -43.0206;
		HI_emcdz_mean_p2[5][1][2] = 98.0836;
		HI_emcdz_mean_p2[5][1][3] = -57.8578;
		HI_emcdz_mean_p2[6][0][0] = -12.4197;
		HI_emcdz_mean_p2[6][0][1] = 20.3198;
		HI_emcdz_mean_p2[6][0][2] = 6.33384;
		HI_emcdz_mean_p2[6][0][3] = -14.8913;
		HI_emcdz_mean_p2[6][1][0] = 2.22016;
		HI_emcdz_mean_p2[6][1][1] = -53.8492;
		HI_emcdz_mean_p2[6][1][2] = 122.588;
		HI_emcdz_mean_p2[6][1][3] = -70.5351;
		HI_emcdz_mean_p2[7][0][0] = -2.07257;
		HI_emcdz_mean_p2[7][0][1] = -31.6667;
		HI_emcdz_mean_p2[7][0][2] = 105.35;
		HI_emcdz_mean_p2[7][0][3] = -73.777;
		HI_emcdz_mean_p2[7][1][0] = -2.39248;
		HI_emcdz_mean_p2[7][1][1] = -15.4699;
		HI_emcdz_mean_p2[7][1][2] = 72.953;
		HI_emcdz_mean_p2[7][1][3] = -52.1685;

		int ichargebin = 0;
		if (charge==1) ichargebin = 1;
		double p0 = LO_emcdz_mean_p0[sect][ichargebin][0]+LO_emcdz_mean_p0[sect][ichargebin][1]/pt+LO_emcdz_mean_p0[sect][ichargebin][2]/(pt*pt)+LO_emcdz_mean_p0[sect][ichargebin][3]/(pt*pt*pt);
		double p1 = LO_emcdz_mean_p1[sect][ichargebin][0]+LO_emcdz_mean_p1[sect][ichargebin][1]/pt+LO_emcdz_mean_p1[sect][ichargebin][2]/(pt*pt)+LO_emcdz_mean_p1[sect][ichargebin][3]/(pt*pt*pt);
		double p2 = LO_emcdz_mean_p2[sect][ichargebin][0]+LO_emcdz_mean_p2[sect][ichargebin][1]/pt+LO_emcdz_mean_p2[sect][ichargebin][2]/(pt*pt)+LO_emcdz_mean_p2[sect][ichargebin][3]/(pt*pt*pt);

		if (pt>=1)
		{
			p0 = HI_emcdz_mean_p0[sect][ichargebin][0]+HI_emcdz_mean_p0[sect][ichargebin][1]/pt+HI_emcdz_mean_p0[sect][ichargebin][2]/(pt*pt)+HI_emcdz_mean_p0[sect][ichargebin][3]/(pt*pt*pt);
			p1 = HI_emcdz_mean_p1[sect][ichargebin][0]+HI_emcdz_mean_p1[sect][ichargebin][1]/pt+HI_emcdz_mean_p1[sect][ichargebin][2]/(pt*pt)+HI_emcdz_mean_p1[sect][ichargebin][3]/(pt*pt*pt);
			p2 = HI_emcdz_mean_p2[sect][ichargebin][0]+HI_emcdz_mean_p2[sect][ichargebin][1]/pt+HI_emcdz_mean_p2[sect][ichargebin][2]/(pt*pt)+HI_emcdz_mean_p2[sect][ichargebin][3]/(pt*pt*pt);
		}

		return p0+p1*(theta-TMath::Pi()/2)+p2*(theta-TMath::Pi()/2)*(theta-TMath::Pi()/2)*(theta-TMath::Pi()/2);
	}


	double Run14AuAuCut::get_emcdz_sigma_data(int charge, int sect, double theta, double pt)//get emcdz sigma
	{ // should match the master recalibrator
		if (sect<0 || sect>7) return -9999;

		double LO_emcdz_sigma_p0[8][2][4] = {0};
		double LO_emcdz_sigma_p1[8][2][4] = {0};
		double HI_emcdz_sigma_p0[8][2][4] = {0};
		double HI_emcdz_sigma_p1[8][2][4] = {0};
		LO_emcdz_sigma_p0[0][0][0] = 0.781745;
		LO_emcdz_sigma_p0[0][0][1] = 0.358631;
		LO_emcdz_sigma_p0[0][0][2] = 0.11752;
		LO_emcdz_sigma_p0[0][0][3] = -0.0117279;
		LO_emcdz_sigma_p0[0][1][0] = 0.398298;
		LO_emcdz_sigma_p0[0][1][1] = 0.894302;
		LO_emcdz_sigma_p0[0][1][2] = -0.0919614;
		LO_emcdz_sigma_p0[0][1][3] = 0.0170335;
		LO_emcdz_sigma_p0[1][0][0] = 0.279668;
		LO_emcdz_sigma_p0[1][0][1] = 1.32442;
		LO_emcdz_sigma_p0[1][0][2] = -0.262802;
		LO_emcdz_sigma_p0[1][0][3] = 0.0367728;
		LO_emcdz_sigma_p0[1][1][0] = -0.0960866;
		LO_emcdz_sigma_p0[1][1][1] = 1.6396;
		LO_emcdz_sigma_p0[1][1][2] = -0.310005;
		LO_emcdz_sigma_p0[1][1][3] = 0.0359828;
		LO_emcdz_sigma_p0[2][0][0] = 0.539628;
		LO_emcdz_sigma_p0[2][0][1] = 0.801606;
		LO_emcdz_sigma_p0[2][0][2] = -0.0853702;
		LO_emcdz_sigma_p0[2][0][3] = 0.0230863;
		LO_emcdz_sigma_p0[2][1][0] = 0.166351;
		LO_emcdz_sigma_p0[2][1][1] = 1.21522;
		LO_emcdz_sigma_p0[2][1][2] = -0.150173;
		LO_emcdz_sigma_p0[2][1][3] = 0.0126833;
		LO_emcdz_sigma_p0[3][0][0] = 1.17889;
		LO_emcdz_sigma_p0[3][0][1] = -0.617344;
		LO_emcdz_sigma_p0[3][0][2] = 0.774567;
		LO_emcdz_sigma_p0[3][0][3] = -0.108054;
		LO_emcdz_sigma_p0[3][1][0] = 0.493733;
		LO_emcdz_sigma_p0[3][1][1] = 0.742105;
		LO_emcdz_sigma_p0[3][1][2] = -0.0158676;
		LO_emcdz_sigma_p0[3][1][3] = 0.00173973;
		LO_emcdz_sigma_p0[4][0][0] = 0.593821;
		LO_emcdz_sigma_p0[4][0][1] = 0.648248;
		LO_emcdz_sigma_p0[4][0][2] = 0.00859752;
		LO_emcdz_sigma_p0[4][0][3] = -0.00196982;
		LO_emcdz_sigma_p0[4][1][0] = 0.94912;
		LO_emcdz_sigma_p0[4][1][1] = -0.184733;
		LO_emcdz_sigma_p0[4][1][2] = 0.573697;
		LO_emcdz_sigma_p0[4][1][3] = -0.0835624;
		LO_emcdz_sigma_p0[5][0][0] = 0.387431;
		LO_emcdz_sigma_p0[5][0][1] = 0.884144;
		LO_emcdz_sigma_p0[5][0][2] = -0.0774211;
		LO_emcdz_sigma_p0[5][0][3] = 0.00799473;
		LO_emcdz_sigma_p0[5][1][0] = 0.565104;
		LO_emcdz_sigma_p0[5][1][1] = 0.684257;
		LO_emcdz_sigma_p0[5][1][2] = -0.0286887;
		LO_emcdz_sigma_p0[5][1][3] = 0.0121623;
		LO_emcdz_sigma_p0[6][0][0] = 0.310014;
		LO_emcdz_sigma_p0[6][0][1] = 1.1151;
		LO_emcdz_sigma_p0[6][0][2] = -0.138915;
		LO_emcdz_sigma_p0[6][0][3] = 0.0203301;
		LO_emcdz_sigma_p0[6][1][0] = 0.136434;
		LO_emcdz_sigma_p0[6][1][1] = 1.33496;
		LO_emcdz_sigma_p0[6][1][2] = -0.235021;
		LO_emcdz_sigma_p0[6][1][3] = 0.0325768;
		LO_emcdz_sigma_p0[7][0][0] = -0.175897;
		LO_emcdz_sigma_p0[7][0][1] = 1.78527;
		LO_emcdz_sigma_p0[7][0][2] = -0.426662;
		LO_emcdz_sigma_p0[7][0][3] = 0.060753;
		LO_emcdz_sigma_p0[7][1][0] = 0.18674;
		LO_emcdz_sigma_p0[7][1][1] = 1.24467;
		LO_emcdz_sigma_p0[7][1][2] = -0.187204;
		LO_emcdz_sigma_p0[7][1][3] = 0.0235825;
		LO_emcdz_sigma_p1[0][0][0] = 1.29659;
		LO_emcdz_sigma_p1[0][0][1] = -0.92286;
		LO_emcdz_sigma_p1[0][0][2] = 0.556025;
		LO_emcdz_sigma_p1[0][0][3] = -0.0675432;
		LO_emcdz_sigma_p1[0][1][0] = 2.40623;
		LO_emcdz_sigma_p1[0][1][1] = -1.85754;
		LO_emcdz_sigma_p1[0][1][2] = 0.477948;
		LO_emcdz_sigma_p1[0][1][3] = 0.0297242;
		LO_emcdz_sigma_p1[1][0][0] = 1.87334;
		LO_emcdz_sigma_p1[1][0][1] = -1.17351;
		LO_emcdz_sigma_p1[1][0][2] = 0.50078;
		LO_emcdz_sigma_p1[1][0][3] = -0.0695399;
		LO_emcdz_sigma_p1[1][1][0] = 1.3639;
		LO_emcdz_sigma_p1[1][1][1] = -0.0668956;
		LO_emcdz_sigma_p1[1][1][2] = -0.190518;
		LO_emcdz_sigma_p1[1][1][3] = 0.064629;
		LO_emcdz_sigma_p1[2][0][0] = -0.448922;
		LO_emcdz_sigma_p1[2][0][1] = 2.68657;
		LO_emcdz_sigma_p1[2][0][2] = -1.64288;
		LO_emcdz_sigma_p1[2][0][3] = 0.306206;
		LO_emcdz_sigma_p1[2][1][0] = 0.239465;
		LO_emcdz_sigma_p1[2][1][1] = 1.50224;
		LO_emcdz_sigma_p1[2][1][2] = -0.824842;
		LO_emcdz_sigma_p1[2][1][3] = 0.125846;
		LO_emcdz_sigma_p1[3][0][0] = -3.3224;
		LO_emcdz_sigma_p1[3][0][1] = 4.50444;
		LO_emcdz_sigma_p1[3][0][2] = -0.390277;
		LO_emcdz_sigma_p1[3][0][3] = -0.0610166;
		LO_emcdz_sigma_p1[3][1][0] = 1.50034;
		LO_emcdz_sigma_p1[3][1][1] = 0.248049;
		LO_emcdz_sigma_p1[3][1][2] = -0.533388;
		LO_emcdz_sigma_p1[3][1][3] = 0.109396;
		LO_emcdz_sigma_p1[4][0][0] = 0.683045;
		LO_emcdz_sigma_p1[4][0][1] = 0.397272;
		LO_emcdz_sigma_p1[4][0][2] = -0.29106;
		LO_emcdz_sigma_p1[4][0][3] = 0.065265;
		LO_emcdz_sigma_p1[4][1][0] = 1.02501;
		LO_emcdz_sigma_p1[4][1][1] = -2.57503;
		LO_emcdz_sigma_p1[4][1][2] = 2.69852;
		LO_emcdz_sigma_p1[4][1][3] = -0.432843;
		LO_emcdz_sigma_p1[5][0][0] = 2.93758;
		LO_emcdz_sigma_p1[5][0][1] = -2.31631;
		LO_emcdz_sigma_p1[5][0][2] = 0.656945;
		LO_emcdz_sigma_p1[5][0][3] = -0.0345423;
		LO_emcdz_sigma_p1[5][1][0] = 0.352043;
		LO_emcdz_sigma_p1[5][1][1] = 1.68105;
		LO_emcdz_sigma_p1[5][1][2] = -1.41368;
		LO_emcdz_sigma_p1[5][1][3] = 0.320884;
		LO_emcdz_sigma_p1[6][0][0] = 1.05386;
		LO_emcdz_sigma_p1[6][0][1] = 1.29862;
		LO_emcdz_sigma_p1[6][0][2] = -0.959757;
		LO_emcdz_sigma_p1[6][0][3] = 0.182111;
		LO_emcdz_sigma_p1[6][1][0] = 3.65338;
		LO_emcdz_sigma_p1[6][1][1] = -2.41798;
		LO_emcdz_sigma_p1[6][1][2] = 0.765994;
		LO_emcdz_sigma_p1[6][1][3] = -0.0804267;
		LO_emcdz_sigma_p1[7][0][0] = 2.18371;
		LO_emcdz_sigma_p1[7][0][1] = -0.276706;
		LO_emcdz_sigma_p1[7][0][2] = -0.476044;
		LO_emcdz_sigma_p1[7][0][3] = 0.183894;
		LO_emcdz_sigma_p1[7][1][0] = 3.92526;
		LO_emcdz_sigma_p1[7][1][1] = -3.04589;
		LO_emcdz_sigma_p1[7][1][2] = 1.05143;
		LO_emcdz_sigma_p1[7][1][3] = -0.120595;

		HI_emcdz_sigma_p0[0][0][0] = 0.592843;
		HI_emcdz_sigma_p0[0][0][1] = 0.991135;
		HI_emcdz_sigma_p0[0][0][2] = -1.13268;
		HI_emcdz_sigma_p0[0][0][3] = 0.808626;
		HI_emcdz_sigma_p0[0][1][0] = 0.575497;
		HI_emcdz_sigma_p0[0][1][1] = 0.860267;
		HI_emcdz_sigma_p0[0][1][2] = -0.578609;
		HI_emcdz_sigma_p0[0][1][3] = 0.392338;
		HI_emcdz_sigma_p0[1][0][0] = 0.73013;
		HI_emcdz_sigma_p0[1][0][1] = 0.0477366;
		HI_emcdz_sigma_p0[1][0][2] = 1.01896;
		HI_emcdz_sigma_p0[1][0][3] = -0.425389;
		HI_emcdz_sigma_p0[1][1][0] = 0.707792;
		HI_emcdz_sigma_p0[1][1][1] = 0.17028;
		HI_emcdz_sigma_p0[1][1][2] = 0.794653;
		HI_emcdz_sigma_p0[1][1][3] = -0.328744;
		HI_emcdz_sigma_p0[2][0][0] = 0.695921;
		HI_emcdz_sigma_p0[2][0][1] = 0.2576;
		HI_emcdz_sigma_p0[2][0][2] = 0.438233;
		HI_emcdz_sigma_p0[2][0][3] = -0.111183;
		HI_emcdz_sigma_p0[2][1][0] = 0.667386;
		HI_emcdz_sigma_p0[2][1][1] = 0.388307;
		HI_emcdz_sigma_p0[2][1][2] = 0.250495;
		HI_emcdz_sigma_p0[2][1][3] = -0.00818169;
		HI_emcdz_sigma_p0[3][0][0] = 0.674034;
		HI_emcdz_sigma_p0[3][0][1] = 0.396247;
		HI_emcdz_sigma_p0[3][0][2] = 0.111927;
		HI_emcdz_sigma_p0[3][0][3] = 0.0609023;
		HI_emcdz_sigma_p0[3][1][0] = 0.684081;
		HI_emcdz_sigma_p0[3][1][1] = 0.217931;
		HI_emcdz_sigma_p0[3][1][2] = 0.551571;
		HI_emcdz_sigma_p0[3][1][3] = -0.227017;
		HI_emcdz_sigma_p0[4][0][0] = 0.743876;
		HI_emcdz_sigma_p0[4][0][1] = 0.382885;
		HI_emcdz_sigma_p0[4][0][2] = 0.15125;
		HI_emcdz_sigma_p0[4][0][3] = 0.0035975;
		HI_emcdz_sigma_p0[4][1][0] = 0.728814;
		HI_emcdz_sigma_p0[4][1][1] = 0.467637;
		HI_emcdz_sigma_p0[4][1][2] = -0.0741789;
		HI_emcdz_sigma_p0[4][1][3] = 0.171719;
		HI_emcdz_sigma_p0[5][0][0] = 0.660259;
		HI_emcdz_sigma_p0[5][0][1] = 0.489096;
		HI_emcdz_sigma_p0[5][0][2] = -0.0560581;
		HI_emcdz_sigma_p0[5][0][3] = 0.151837;
		HI_emcdz_sigma_p0[5][1][0] = 0.657516;
		HI_emcdz_sigma_p0[5][1][1] = 0.405253;
		HI_emcdz_sigma_p0[5][1][2] = 0.142047;
		HI_emcdz_sigma_p0[5][1][3] = 0.028482;
		HI_emcdz_sigma_p0[6][0][0] = 0.705875;
		HI_emcdz_sigma_p0[6][0][1] = 0.288525;
		HI_emcdz_sigma_p0[6][0][2] = 0.366028;
		HI_emcdz_sigma_p0[6][0][3] = -0.0244192;
		HI_emcdz_sigma_p0[6][1][0] = 0.731711;
		HI_emcdz_sigma_p0[6][1][1] = 0.111752;
		HI_emcdz_sigma_p0[6][1][2] = 0.649058;
		HI_emcdz_sigma_p0[6][1][3] = -0.18174;
		HI_emcdz_sigma_p0[7][0][0] = 0.715996;
		HI_emcdz_sigma_p0[7][0][1] = 0.317284;
		HI_emcdz_sigma_p0[7][0][2] = 0.432829;
		HI_emcdz_sigma_p0[7][0][3] = -0.148073;
		HI_emcdz_sigma_p0[7][1][0] = 0.797007;
		HI_emcdz_sigma_p0[7][1][1] = -0.157758;
		HI_emcdz_sigma_p0[7][1][2] = 1.18421;
		HI_emcdz_sigma_p0[7][1][3] = -0.529478;
		HI_emcdz_sigma_p1[0][0][0] = 2.02414;
		HI_emcdz_sigma_p1[0][0][1] = -4.99255;
		HI_emcdz_sigma_p1[0][0][2] = 10.8596;
		HI_emcdz_sigma_p1[0][0][3] = -7.16741;
		HI_emcdz_sigma_p1[0][1][0] = 3.41405;
		HI_emcdz_sigma_p1[0][1][1] = -10.4248;
		HI_emcdz_sigma_p1[0][1][2] = 17.2871;
		HI_emcdz_sigma_p1[0][1][3] = -9.56233;
		HI_emcdz_sigma_p1[1][0][0] = 2.01226;
		HI_emcdz_sigma_p1[1][0][1] = 1.12216;
		HI_emcdz_sigma_p1[1][0][2] = -4.37052;
		HI_emcdz_sigma_p1[1][0][3] = 2.64717;
		HI_emcdz_sigma_p1[1][1][0] = 1.41182;
		HI_emcdz_sigma_p1[1][1][1] = 2.44108;
		HI_emcdz_sigma_p1[1][1][2] = -5.00449;
		HI_emcdz_sigma_p1[1][1][3] = 2.53675;
		HI_emcdz_sigma_p1[2][0][0] = 0.789944;
		HI_emcdz_sigma_p1[2][0][1] = 5.41819;
		HI_emcdz_sigma_p1[2][0][2] = -10.5324;
		HI_emcdz_sigma_p1[2][0][3] = 5.40676;
		HI_emcdz_sigma_p1[2][1][0] = 1.43524;
		HI_emcdz_sigma_p1[2][1][1] = 0.904618;
		HI_emcdz_sigma_p1[2][1][2] = -2.35053;
		HI_emcdz_sigma_p1[2][1][3] = 1.00339;
		HI_emcdz_sigma_p1[3][0][0] = 5.05865;
		HI_emcdz_sigma_p1[3][0][1] = -12.3054;
		HI_emcdz_sigma_p1[3][0][2] = 14.953;
		HI_emcdz_sigma_p1[3][0][3] = -6.15497;
		HI_emcdz_sigma_p1[3][1][0] = 5.1871;
		HI_emcdz_sigma_p1[3][1][1] = -13.643;
		HI_emcdz_sigma_p1[3][1][2] = 18.036;
		HI_emcdz_sigma_p1[3][1][3] = -8.44065;
		HI_emcdz_sigma_p1[4][0][0] = 1.60537;
		HI_emcdz_sigma_p1[4][0][1] = 0.421398;
		HI_emcdz_sigma_p1[4][0][2] = -2.16882;
		HI_emcdz_sigma_p1[4][0][3] = 0.966349;
		HI_emcdz_sigma_p1[4][1][0] = 2.29675;
		HI_emcdz_sigma_p1[4][1][1] = -3.70102;
		HI_emcdz_sigma_p1[4][1][2] = 6.08038;
		HI_emcdz_sigma_p1[4][1][3] = -3.76372;
		HI_emcdz_sigma_p1[5][0][0] = 1.1602;
		HI_emcdz_sigma_p1[5][0][1] = 1.20178;
		HI_emcdz_sigma_p1[5][0][2] = -0.647126;
		HI_emcdz_sigma_p1[5][0][3] = -0.933802;
		HI_emcdz_sigma_p1[5][1][0] = 2.00513;
		HI_emcdz_sigma_p1[5][1][1] = -0.883934;
		HI_emcdz_sigma_p1[5][1][2] = -0.282649;
		HI_emcdz_sigma_p1[5][1][3] = 0.0646189;
		HI_emcdz_sigma_p1[6][0][0] = 2.3926;
		HI_emcdz_sigma_p1[6][0][1] = 2.05989;
		HI_emcdz_sigma_p1[6][0][2] = -2.70793;
		HI_emcdz_sigma_p1[6][0][3] = 0.0455155;
		HI_emcdz_sigma_p1[6][1][0] = 2.42491;
		HI_emcdz_sigma_p1[6][1][1] = 3.89364;
		HI_emcdz_sigma_p1[6][1][2] = -8.1212;
		HI_emcdz_sigma_p1[6][1][3] = 3.85266;
		HI_emcdz_sigma_p1[7][0][0] = 3.14994;
		HI_emcdz_sigma_p1[7][0][1] = 0.989185;
		HI_emcdz_sigma_p1[7][0][2] = -6.38257;
		HI_emcdz_sigma_p1[7][0][3] = 4.22533;
		HI_emcdz_sigma_p1[7][1][0] = 3.23857;
		HI_emcdz_sigma_p1[7][1][1] = 0.582878;
		HI_emcdz_sigma_p1[7][1][2] = -5.00292;
		HI_emcdz_sigma_p1[7][1][3] = 3.08389;

		int ichargebin = 0;
		if (charge==1) ichargebin = 1;
		double p0 = LO_emcdz_sigma_p0[sect][ichargebin][0]+LO_emcdz_sigma_p0[sect][ichargebin][1]/pt+LO_emcdz_sigma_p0[sect][ichargebin][2]/(pt*pt)+LO_emcdz_sigma_p0[sect][ichargebin][3]/(pt*pt*pt);
		double p1 = LO_emcdz_sigma_p1[sect][ichargebin][0]+LO_emcdz_sigma_p1[sect][ichargebin][1]/pt+LO_emcdz_sigma_p1[sect][ichargebin][2]/(pt*pt)+LO_emcdz_sigma_p1[sect][ichargebin][3]/(pt*pt*pt);

		if (pt>=1)
		{
			p0 = HI_emcdz_sigma_p0[sect][ichargebin][0]+HI_emcdz_sigma_p0[sect][ichargebin][1]/pt+HI_emcdz_sigma_p0[sect][ichargebin][2]/(pt*pt)+HI_emcdz_sigma_p0[sect][ichargebin][3]/(pt*pt*pt);
			p1 = HI_emcdz_sigma_p1[sect][ichargebin][0]+HI_emcdz_sigma_p1[sect][ichargebin][1]/pt+HI_emcdz_sigma_p1[sect][ichargebin][2]/(pt*pt)+HI_emcdz_sigma_p1[sect][ichargebin][3]/(pt*pt*pt);
		}

		return p0+p1*(theta-TMath::Pi()/2)*(theta-TMath::Pi()/2);
	}


	float Run14AuAuCut::calculate_dphi(PHCentralTrack* _trk, int itrk, emcClusterContent* _clust)
	{
		if (fabs(_trk->get_pemcx(itrk))>700 || fabs(_clust->x())>700) return -999;
		if (fabs(_trk->get_pemcy(itrk))>700 || fabs(_clust->y())>700) return -999;

		TVector2 trk_vec(_trk->get_pemcx(itrk),_trk->get_pemcy(itrk));
		TVector2 clust_vec(_clust->x(),_clust->y());

		float dphi = clust_vec.Phi()-trk_vec.Phi();
		//convert to range [-pi,pi]
		if (dphi>TMath::Pi()) dphi -= 2*TMath::Pi();
		if (dphi<-TMath::Pi()) dphi += 2*TMath::Pi();

		return dphi;

	}



	float Run14AuAuCut::calculate_dz(PHCentralTrack* _trk, int itrk,emcClusterContent* _clust)
	{
		if (fabs(_trk->get_pemcz(itrk))>700 || fabs(_clust->z())>700) return -999;
		return _clust->z()-_trk->get_pemcz(itrk);
	}

	float Run14AuAuCut::sigmalized_dist(PHCentralTrack* _trk,int itrk, emcClusterContent* _clust)
	{
		double temp_dphi = calculate_dphi(_trk,itrk,_clust);
		double temp_dz = calculate_dz(_trk,itrk,_clust);
		double temp_pt = sqrt(pow(_trk->get_py(itrk),2)+pow(_trk->get_px(itrk),2));

		int sect=-999;
		_trk->get_dcarm(itrk) == 0 ? sect = 7 - _trk->get_sect(itrk) : sect = _trk->get_sect(itrk);

		double temp_sdphi = (temp_dphi-get_emcdphi_mean_data(_trk->get_charge(itrk),sect,_trk->get_zed(itrk),temp_pt))/get_emcdphi_sigma_data(_trk->get_charge(itrk),sect,_trk->get_zed(itrk),temp_pt);
		double temp_sdz = (temp_dz-get_emcdz_mean_data(_trk->get_charge(itrk),sect,_trk->get_the0(itrk),temp_pt))/get_emcdz_sigma_data(_trk->get_charge(itrk),sect,_trk->get_the0(itrk),temp_pt);

		return sqrt(pow(temp_sdphi,2)+pow(temp_sdz,2)); // sigmalized distance
	}

	float Run14AuAuCut::get_stoch2(float ecore, float ecent, float chi2)
	{  
		return (0.3+4*exp(-ecore/ecent))*(1.9-0.67*chi2);
	}

	float Run14AuAuCut::get_board(float phi_dc)
	{
		if ( phi_dc>1.57 ) return ((3.72402-phi_dc+0.008047*cos(phi_dc+0.87851))/0.01963496);
		return ((0.573231+phi_dc-0.0046*cos(phi_dc+0.05721))/0.01963496);
	}

	void Run14AuAuCut::init_rungroup()
	{
		for (int igrp = 0; igrp < N_RUN_GRP; ++igrp)
		{
			for (int irun = 0; irun < MAX_RUN; ++irun)
			{
				dcmap_runs[igrp][irun] = -9999;
			}
		}

		// run group 1
		int igrp = 1;
		for (int irun = 0; irun < N_dcmap_runs_rg1; ++irun)
		{
			dcmap_runs[igrp][irun] = dcmap_runs_rg1[irun];
		}

		// run group 2
		igrp = 2;
		for (int irun = 0; irun < N_dcmap_runs_rg2; ++irun)
		{
			dcmap_runs[igrp][irun] = dcmap_runs_rg2[irun];
		}

		// run group 3
		igrp = 3;
		for (int irun = 0; irun < N_dcmap_runs_rg3; ++irun)
		{
			dcmap_runs[igrp][irun] = dcmap_runs_rg3[irun];
		}

		// run group 4
		igrp = 4;
		for (int irun = 0; irun < N_dcmap_runs_rg4; ++irun)
		{
			dcmap_runs[igrp][irun] = dcmap_runs_rg4[irun];
		}

		// run group 5
		igrp = 5;
		for (int irun = 0; irun < N_dcmap_runs_rg5; ++irun)
		{
			dcmap_runs[igrp][irun] = dcmap_runs_rg5[irun];
		}

		// run group 6
		igrp = 6;
		for (int irun = 0; irun < N_dcmap_runs_rg6; ++irun)
		{
			dcmap_runs[igrp][irun] = dcmap_runs_rg6[irun];
		}

		// run group 7
		igrp = 7;
		for (int irun = 0; irun < N_dcmap_runs_rg7; ++irun)
		{
			dcmap_runs[igrp][irun] = dcmap_runs_rg7[irun];
		}

		// run group 8
		igrp = 8;
		for (int irun = 0; irun < N_dcmap_runs_rg8; ++irun)
		{
			dcmap_runs[igrp][irun] = dcmap_runs_rg8[irun];
		}
	}

	int Run14AuAuCut::get_rungroup(int run_num)
	{
		for (int igrp = 0; igrp < N_RUN_GRP; ++igrp)
		{
			for (int irun = 0; irun < MAX_RUN; ++irun)
			{
				if ( run_num==dcmap_runs[igrp][irun] ) return igrp;
			}
		}
		return 0; // no match (bad runs)
	}

	void Run14AuAuCut::init_dead_area()
	{
		for (int i = 0; i < N_RUN_GRP; ++i)
		{
			for (int j = 0; j < N_SIDE; ++j)
			{
				for (int k = 0; k < N_ARM; ++k)
				{
					for (int l = 0; l < MAX_DEAD_AREA; ++l)
					{
						dcmap_xx1[i][j][k][l] = -9999;
						dcmap_yy1[i][j][k][l] = -9999;
						dcmap_xx2[i][j][k][l] = -9999;
						dcmap_yy2[i][j][k][l] = -9999;
						dcmap_xx3[i][j][k][l] = -9999;
						dcmap_yy3[i][j][k][l] = -9999;
						dcmap_xx4[i][j][k][l] = -9999;
						dcmap_yy4[i][j][k][l] = -9999;
					}
				}
			}
		}

		// run group 1
		int igrp = 1;
		for (int iarea = 0; iarea < (int)(N_ES_rg1/4.); ++iarea)
		{
			dcmap_xx1[igrp][0][0][iarea] = dcmap_x_ES_rg1[4*iarea];
			dcmap_yy1[igrp][0][0][iarea] = dcmap_y_ES_rg1[4*iarea];
			dcmap_xx2[igrp][0][0][iarea] = dcmap_x_ES_rg1[4*iarea+1];
			dcmap_yy2[igrp][0][0][iarea] = dcmap_y_ES_rg1[4*iarea+1];
			dcmap_xx3[igrp][0][0][iarea] = dcmap_x_ES_rg1[4*iarea+2];
			dcmap_yy3[igrp][0][0][iarea] = dcmap_y_ES_rg1[4*iarea+2];
			dcmap_xx4[igrp][0][0][iarea] = dcmap_x_ES_rg1[4*iarea+3];
			dcmap_yy4[igrp][0][0][iarea] = dcmap_y_ES_rg1[4*iarea+3];
		}
		for (int iarea = 0; iarea < (int)(N_WS_rg1/4.); ++iarea)
		{
			dcmap_xx1[igrp][0][1][iarea] = dcmap_x_WS_rg1[4*iarea];
			dcmap_yy1[igrp][0][1][iarea] = dcmap_y_WS_rg1[4*iarea];
			dcmap_xx2[igrp][0][1][iarea] = dcmap_x_WS_rg1[4*iarea+1];
			dcmap_yy2[igrp][0][1][iarea] = dcmap_y_WS_rg1[4*iarea+1];
			dcmap_xx3[igrp][0][1][iarea] = dcmap_x_WS_rg1[4*iarea+2];
			dcmap_yy3[igrp][0][1][iarea] = dcmap_y_WS_rg1[4*iarea+2];
			dcmap_xx4[igrp][0][1][iarea] = dcmap_x_WS_rg1[4*iarea+3];
			dcmap_yy4[igrp][0][1][iarea] = dcmap_y_WS_rg1[4*iarea+3];
		}
		for (int iarea = 0; iarea < (int)(N_EN_rg1/4.); ++iarea)
		{
			dcmap_xx1[igrp][1][0][iarea] = dcmap_x_EN_rg1[4*iarea];
			dcmap_yy1[igrp][1][0][iarea] = dcmap_y_EN_rg1[4*iarea];
			dcmap_xx2[igrp][1][0][iarea] = dcmap_x_EN_rg1[4*iarea+1];
			dcmap_yy2[igrp][1][0][iarea] = dcmap_y_EN_rg1[4*iarea+1];
			dcmap_xx3[igrp][1][0][iarea] = dcmap_x_EN_rg1[4*iarea+2];
			dcmap_yy3[igrp][1][0][iarea] = dcmap_y_EN_rg1[4*iarea+2];
			dcmap_xx4[igrp][1][0][iarea] = dcmap_x_EN_rg1[4*iarea+3];
			dcmap_yy4[igrp][1][0][iarea] = dcmap_y_EN_rg1[4*iarea+3];
		}
		for (int iarea = 0; iarea < (int)(N_WN_rg1/4.); ++iarea)
		{
			dcmap_xx1[igrp][1][1][iarea] = dcmap_x_WN_rg1[4*iarea];
			dcmap_yy1[igrp][1][1][iarea] = dcmap_y_WN_rg1[4*iarea];
			dcmap_xx2[igrp][1][1][iarea] = dcmap_x_WN_rg1[4*iarea+1];
			dcmap_yy2[igrp][1][1][iarea] = dcmap_y_WN_rg1[4*iarea+1];
			dcmap_xx3[igrp][1][1][iarea] = dcmap_x_WN_rg1[4*iarea+2];
			dcmap_yy3[igrp][1][1][iarea] = dcmap_y_WN_rg1[4*iarea+2];
			dcmap_xx4[igrp][1][1][iarea] = dcmap_x_WN_rg1[4*iarea+3];
			dcmap_yy4[igrp][1][1][iarea] = dcmap_y_WN_rg1[4*iarea+3];
		}

		// run group 2
		igrp = 2;
		for (int iarea = 0; iarea < (int)(N_ES_rg2/4.); ++iarea)
		{
			dcmap_xx1[igrp][0][0][iarea] = dcmap_x_ES_rg2[4*iarea];
			dcmap_yy1[igrp][0][0][iarea] = dcmap_y_ES_rg2[4*iarea];
			dcmap_xx2[igrp][0][0][iarea] = dcmap_x_ES_rg2[4*iarea+1];
			dcmap_yy2[igrp][0][0][iarea] = dcmap_y_ES_rg2[4*iarea+1];
			dcmap_xx3[igrp][0][0][iarea] = dcmap_x_ES_rg2[4*iarea+2];
			dcmap_yy3[igrp][0][0][iarea] = dcmap_y_ES_rg2[4*iarea+2];
			dcmap_xx4[igrp][0][0][iarea] = dcmap_x_ES_rg2[4*iarea+3];
			dcmap_yy4[igrp][0][0][iarea] = dcmap_y_ES_rg2[4*iarea+3];
		}
		for (int iarea = 0; iarea < (int)(N_WS_rg2/4.); ++iarea)
		{
			dcmap_xx1[igrp][0][1][iarea] = dcmap_x_WS_rg2[4*iarea];
			dcmap_yy1[igrp][0][1][iarea] = dcmap_y_WS_rg2[4*iarea];
			dcmap_xx2[igrp][0][1][iarea] = dcmap_x_WS_rg2[4*iarea+1];
			dcmap_yy2[igrp][0][1][iarea] = dcmap_y_WS_rg2[4*iarea+1];
			dcmap_xx3[igrp][0][1][iarea] = dcmap_x_WS_rg2[4*iarea+2];
			dcmap_yy3[igrp][0][1][iarea] = dcmap_y_WS_rg2[4*iarea+2];
			dcmap_xx4[igrp][0][1][iarea] = dcmap_x_WS_rg2[4*iarea+3];
			dcmap_yy4[igrp][0][1][iarea] = dcmap_y_WS_rg2[4*iarea+3];
		}
		for (int iarea = 0; iarea < (int)(N_EN_rg2/4.); ++iarea)
		{
			dcmap_xx1[igrp][1][0][iarea] = dcmap_x_EN_rg2[4*iarea];
			dcmap_yy1[igrp][1][0][iarea] = dcmap_y_EN_rg2[4*iarea];
			dcmap_xx2[igrp][1][0][iarea] = dcmap_x_EN_rg2[4*iarea+1];
			dcmap_yy2[igrp][1][0][iarea] = dcmap_y_EN_rg2[4*iarea+1];
			dcmap_xx3[igrp][1][0][iarea] = dcmap_x_EN_rg2[4*iarea+2];
			dcmap_yy3[igrp][1][0][iarea] = dcmap_y_EN_rg2[4*iarea+2];
			dcmap_xx4[igrp][1][0][iarea] = dcmap_x_EN_rg2[4*iarea+3];
			dcmap_yy4[igrp][1][0][iarea] = dcmap_y_EN_rg2[4*iarea+3];
		}
		for (int iarea = 0; iarea < (int)(N_WN_rg2/4.); ++iarea)
		{
			dcmap_xx1[igrp][1][1][iarea] = dcmap_x_WN_rg2[4*iarea];
			dcmap_yy1[igrp][1][1][iarea] = dcmap_y_WN_rg2[4*iarea];
			dcmap_xx2[igrp][1][1][iarea] = dcmap_x_WN_rg2[4*iarea+1];
			dcmap_yy2[igrp][1][1][iarea] = dcmap_y_WN_rg2[4*iarea+1];
			dcmap_xx3[igrp][1][1][iarea] = dcmap_x_WN_rg2[4*iarea+2];
			dcmap_yy3[igrp][1][1][iarea] = dcmap_y_WN_rg2[4*iarea+2];
			dcmap_xx4[igrp][1][1][iarea] = dcmap_x_WN_rg2[4*iarea+3];
			dcmap_yy4[igrp][1][1][iarea] = dcmap_y_WN_rg2[4*iarea+3];
		}

		// run group 3
		igrp = 3;
		for (int iarea = 0; iarea < (int)(N_ES_rg3/4.); ++iarea)
		{
			dcmap_xx1[igrp][0][0][iarea] = dcmap_x_ES_rg3[4*iarea];
			dcmap_yy1[igrp][0][0][iarea] = dcmap_y_ES_rg3[4*iarea];
			dcmap_xx2[igrp][0][0][iarea] = dcmap_x_ES_rg3[4*iarea+1];
			dcmap_yy2[igrp][0][0][iarea] = dcmap_y_ES_rg3[4*iarea+1];
			dcmap_xx3[igrp][0][0][iarea] = dcmap_x_ES_rg3[4*iarea+2];
			dcmap_yy3[igrp][0][0][iarea] = dcmap_y_ES_rg3[4*iarea+2];
			dcmap_xx4[igrp][0][0][iarea] = dcmap_x_ES_rg3[4*iarea+3];
			dcmap_yy4[igrp][0][0][iarea] = dcmap_y_ES_rg3[4*iarea+3];
		}
		for (int iarea = 0; iarea < (int)(N_WS_rg3/4.); ++iarea)
		{
			dcmap_xx1[igrp][0][1][iarea] = dcmap_x_WS_rg3[4*iarea];
			dcmap_yy1[igrp][0][1][iarea] = dcmap_y_WS_rg3[4*iarea];
			dcmap_xx2[igrp][0][1][iarea] = dcmap_x_WS_rg3[4*iarea+1];
			dcmap_yy2[igrp][0][1][iarea] = dcmap_y_WS_rg3[4*iarea+1];
			dcmap_xx3[igrp][0][1][iarea] = dcmap_x_WS_rg3[4*iarea+2];
			dcmap_yy3[igrp][0][1][iarea] = dcmap_y_WS_rg3[4*iarea+2];
			dcmap_xx4[igrp][0][1][iarea] = dcmap_x_WS_rg3[4*iarea+3];
			dcmap_yy4[igrp][0][1][iarea] = dcmap_y_WS_rg3[4*iarea+3];
		}
		for (int iarea = 0; iarea < (int)(N_EN_rg3/4.); ++iarea)
		{
			dcmap_xx1[igrp][1][0][iarea] = dcmap_x_EN_rg3[4*iarea];
			dcmap_yy1[igrp][1][0][iarea] = dcmap_y_EN_rg3[4*iarea];
			dcmap_xx2[igrp][1][0][iarea] = dcmap_x_EN_rg3[4*iarea+1];
			dcmap_yy2[igrp][1][0][iarea] = dcmap_y_EN_rg3[4*iarea+1];
			dcmap_xx3[igrp][1][0][iarea] = dcmap_x_EN_rg3[4*iarea+2];
			dcmap_yy3[igrp][1][0][iarea] = dcmap_y_EN_rg3[4*iarea+2];
			dcmap_xx4[igrp][1][0][iarea] = dcmap_x_EN_rg3[4*iarea+3];
			dcmap_yy4[igrp][1][0][iarea] = dcmap_y_EN_rg3[4*iarea+3];
		}
		for (int iarea = 0; iarea < (int)(N_WN_rg3/4.); ++iarea)
		{
			dcmap_xx1[igrp][1][1][iarea] = dcmap_x_WN_rg3[4*iarea];
			dcmap_yy1[igrp][1][1][iarea] = dcmap_y_WN_rg3[4*iarea];
			dcmap_xx2[igrp][1][1][iarea] = dcmap_x_WN_rg3[4*iarea+1];
			dcmap_yy2[igrp][1][1][iarea] = dcmap_y_WN_rg3[4*iarea+1];
			dcmap_xx3[igrp][1][1][iarea] = dcmap_x_WN_rg3[4*iarea+2];
			dcmap_yy3[igrp][1][1][iarea] = dcmap_y_WN_rg3[4*iarea+2];
			dcmap_xx4[igrp][1][1][iarea] = dcmap_x_WN_rg3[4*iarea+3];
			dcmap_yy4[igrp][1][1][iarea] = dcmap_y_WN_rg3[4*iarea+3];
		}

		// run group 4
		igrp = 4;
		for (int iarea = 0; iarea < (int)(N_ES_rg4/4.); ++iarea)
		{
			dcmap_xx1[igrp][0][0][iarea] = dcmap_x_ES_rg4[4*iarea];
			dcmap_yy1[igrp][0][0][iarea] = dcmap_y_ES_rg4[4*iarea];
			dcmap_xx2[igrp][0][0][iarea] = dcmap_x_ES_rg4[4*iarea+1];
			dcmap_yy2[igrp][0][0][iarea] = dcmap_y_ES_rg4[4*iarea+1];
			dcmap_xx3[igrp][0][0][iarea] = dcmap_x_ES_rg4[4*iarea+2];
			dcmap_yy3[igrp][0][0][iarea] = dcmap_y_ES_rg4[4*iarea+2];
			dcmap_xx4[igrp][0][0][iarea] = dcmap_x_ES_rg4[4*iarea+3];
			dcmap_yy4[igrp][0][0][iarea] = dcmap_y_ES_rg4[4*iarea+3];
		}
		for (int iarea = 0; iarea < (int)(N_WS_rg4/4.); ++iarea)
		{
			dcmap_xx1[igrp][0][1][iarea] = dcmap_x_WS_rg4[4*iarea];
			dcmap_yy1[igrp][0][1][iarea] = dcmap_y_WS_rg4[4*iarea];
			dcmap_xx2[igrp][0][1][iarea] = dcmap_x_WS_rg4[4*iarea+1];
			dcmap_yy2[igrp][0][1][iarea] = dcmap_y_WS_rg4[4*iarea+1];
			dcmap_xx3[igrp][0][1][iarea] = dcmap_x_WS_rg4[4*iarea+2];
			dcmap_yy3[igrp][0][1][iarea] = dcmap_y_WS_rg4[4*iarea+2];
			dcmap_xx4[igrp][0][1][iarea] = dcmap_x_WS_rg4[4*iarea+3];
			dcmap_yy4[igrp][0][1][iarea] = dcmap_y_WS_rg4[4*iarea+3];
		}
		for (int iarea = 0; iarea < (int)(N_EN_rg4/4.); ++iarea)
		{
			dcmap_xx1[igrp][1][0][iarea] = dcmap_x_EN_rg4[4*iarea];
			dcmap_yy1[igrp][1][0][iarea] = dcmap_y_EN_rg4[4*iarea];
			dcmap_xx2[igrp][1][0][iarea] = dcmap_x_EN_rg4[4*iarea+1];
			dcmap_yy2[igrp][1][0][iarea] = dcmap_y_EN_rg4[4*iarea+1];
			dcmap_xx3[igrp][1][0][iarea] = dcmap_x_EN_rg4[4*iarea+2];
			dcmap_yy3[igrp][1][0][iarea] = dcmap_y_EN_rg4[4*iarea+2];
			dcmap_xx4[igrp][1][0][iarea] = dcmap_x_EN_rg4[4*iarea+3];
			dcmap_yy4[igrp][1][0][iarea] = dcmap_y_EN_rg4[4*iarea+3];
		}
		for (int iarea = 0; iarea < (int)(N_WN_rg4/4.); ++iarea)
		{
			dcmap_xx1[igrp][1][1][iarea] = dcmap_x_WN_rg4[4*iarea];
			dcmap_yy1[igrp][1][1][iarea] = dcmap_y_WN_rg4[4*iarea];
			dcmap_xx2[igrp][1][1][iarea] = dcmap_x_WN_rg4[4*iarea+1];
			dcmap_yy2[igrp][1][1][iarea] = dcmap_y_WN_rg4[4*iarea+1];
			dcmap_xx3[igrp][1][1][iarea] = dcmap_x_WN_rg4[4*iarea+2];
			dcmap_yy3[igrp][1][1][iarea] = dcmap_y_WN_rg4[4*iarea+2];
			dcmap_xx4[igrp][1][1][iarea] = dcmap_x_WN_rg4[4*iarea+3];
			dcmap_yy4[igrp][1][1][iarea] = dcmap_y_WN_rg4[4*iarea+3];
		}

		// run group 5
		igrp = 5;
		for (int iarea = 0; iarea < (int)(N_ES_rg5/4.); ++iarea)
		{
			dcmap_xx1[igrp][0][0][iarea] = dcmap_x_ES_rg5[4*iarea];
			dcmap_yy1[igrp][0][0][iarea] = dcmap_y_ES_rg5[4*iarea];
			dcmap_xx2[igrp][0][0][iarea] = dcmap_x_ES_rg5[4*iarea+1];
			dcmap_yy2[igrp][0][0][iarea] = dcmap_y_ES_rg5[4*iarea+1];
			dcmap_xx3[igrp][0][0][iarea] = dcmap_x_ES_rg5[4*iarea+2];
			dcmap_yy3[igrp][0][0][iarea] = dcmap_y_ES_rg5[4*iarea+2];
			dcmap_xx4[igrp][0][0][iarea] = dcmap_x_ES_rg5[4*iarea+3];
			dcmap_yy4[igrp][0][0][iarea] = dcmap_y_ES_rg5[4*iarea+3];
		}
		for (int iarea = 0; iarea < (int)(N_WS_rg5/4.); ++iarea)
		{
			dcmap_xx1[igrp][0][1][iarea] = dcmap_x_WS_rg5[4*iarea];
			dcmap_yy1[igrp][0][1][iarea] = dcmap_y_WS_rg5[4*iarea];
			dcmap_xx2[igrp][0][1][iarea] = dcmap_x_WS_rg5[4*iarea+1];
			dcmap_yy2[igrp][0][1][iarea] = dcmap_y_WS_rg5[4*iarea+1];
			dcmap_xx3[igrp][0][1][iarea] = dcmap_x_WS_rg5[4*iarea+2];
			dcmap_yy3[igrp][0][1][iarea] = dcmap_y_WS_rg5[4*iarea+2];
			dcmap_xx4[igrp][0][1][iarea] = dcmap_x_WS_rg5[4*iarea+3];
			dcmap_yy4[igrp][0][1][iarea] = dcmap_y_WS_rg5[4*iarea+3];
		}
		for (int iarea = 0; iarea < (int)(N_EN_rg5/4.); ++iarea)
		{
			dcmap_xx1[igrp][1][0][iarea] = dcmap_x_EN_rg5[4*iarea];
			dcmap_yy1[igrp][1][0][iarea] = dcmap_y_EN_rg5[4*iarea];
			dcmap_xx2[igrp][1][0][iarea] = dcmap_x_EN_rg5[4*iarea+1];
			dcmap_yy2[igrp][1][0][iarea] = dcmap_y_EN_rg5[4*iarea+1];
			dcmap_xx3[igrp][1][0][iarea] = dcmap_x_EN_rg5[4*iarea+2];
			dcmap_yy3[igrp][1][0][iarea] = dcmap_y_EN_rg5[4*iarea+2];
			dcmap_xx4[igrp][1][0][iarea] = dcmap_x_EN_rg5[4*iarea+3];
			dcmap_yy4[igrp][1][0][iarea] = dcmap_y_EN_rg5[4*iarea+3];
		}
		for (int iarea = 0; iarea < (int)(N_WN_rg5/4.); ++iarea)
		{
			dcmap_xx1[igrp][1][1][iarea] = dcmap_x_WN_rg5[4*iarea];
			dcmap_yy1[igrp][1][1][iarea] = dcmap_y_WN_rg5[4*iarea];
			dcmap_xx2[igrp][1][1][iarea] = dcmap_x_WN_rg5[4*iarea+1];
			dcmap_yy2[igrp][1][1][iarea] = dcmap_y_WN_rg5[4*iarea+1];
			dcmap_xx3[igrp][1][1][iarea] = dcmap_x_WN_rg5[4*iarea+2];
			dcmap_yy3[igrp][1][1][iarea] = dcmap_y_WN_rg5[4*iarea+2];
			dcmap_xx4[igrp][1][1][iarea] = dcmap_x_WN_rg5[4*iarea+3];
			dcmap_yy4[igrp][1][1][iarea] = dcmap_y_WN_rg5[4*iarea+3];
		}

		// run group 6
		igrp = 6;
		for (int iarea = 0; iarea < (int)(N_ES_rg6/4.); ++iarea)
		{
			dcmap_xx1[igrp][0][0][iarea] = dcmap_x_ES_rg6[4*iarea];
			dcmap_yy1[igrp][0][0][iarea] = dcmap_y_ES_rg6[4*iarea];
			dcmap_xx2[igrp][0][0][iarea] = dcmap_x_ES_rg6[4*iarea+1];
			dcmap_yy2[igrp][0][0][iarea] = dcmap_y_ES_rg6[4*iarea+1];
			dcmap_xx3[igrp][0][0][iarea] = dcmap_x_ES_rg6[4*iarea+2];
			dcmap_yy3[igrp][0][0][iarea] = dcmap_y_ES_rg6[4*iarea+2];
			dcmap_xx4[igrp][0][0][iarea] = dcmap_x_ES_rg6[4*iarea+3];
			dcmap_yy4[igrp][0][0][iarea] = dcmap_y_ES_rg6[4*iarea+3];
		}
		for (int iarea = 0; iarea < (int)(N_WS_rg6/4.); ++iarea)
		{
			dcmap_xx1[igrp][0][1][iarea] = dcmap_x_WS_rg6[4*iarea];
			dcmap_yy1[igrp][0][1][iarea] = dcmap_y_WS_rg6[4*iarea];
			dcmap_xx2[igrp][0][1][iarea] = dcmap_x_WS_rg6[4*iarea+1];
			dcmap_yy2[igrp][0][1][iarea] = dcmap_y_WS_rg6[4*iarea+1];
			dcmap_xx3[igrp][0][1][iarea] = dcmap_x_WS_rg6[4*iarea+2];
			dcmap_yy3[igrp][0][1][iarea] = dcmap_y_WS_rg6[4*iarea+2];
			dcmap_xx4[igrp][0][1][iarea] = dcmap_x_WS_rg6[4*iarea+3];
			dcmap_yy4[igrp][0][1][iarea] = dcmap_y_WS_rg6[4*iarea+3];
		}
		for (int iarea = 0; iarea < (int)(N_EN_rg6/4.); ++iarea)
		{
			dcmap_xx1[igrp][1][0][iarea] = dcmap_x_EN_rg6[4*iarea];
			dcmap_yy1[igrp][1][0][iarea] = dcmap_y_EN_rg6[4*iarea];
			dcmap_xx2[igrp][1][0][iarea] = dcmap_x_EN_rg6[4*iarea+1];
			dcmap_yy2[igrp][1][0][iarea] = dcmap_y_EN_rg6[4*iarea+1];
			dcmap_xx3[igrp][1][0][iarea] = dcmap_x_EN_rg6[4*iarea+2];
			dcmap_yy3[igrp][1][0][iarea] = dcmap_y_EN_rg6[4*iarea+2];
			dcmap_xx4[igrp][1][0][iarea] = dcmap_x_EN_rg6[4*iarea+3];
			dcmap_yy4[igrp][1][0][iarea] = dcmap_y_EN_rg6[4*iarea+3];
		}
		for (int iarea = 0; iarea < (int)(N_WN_rg6/4.); ++iarea)
		{
			dcmap_xx1[igrp][1][1][iarea] = dcmap_x_WN_rg6[4*iarea];
			dcmap_yy1[igrp][1][1][iarea] = dcmap_y_WN_rg6[4*iarea];
			dcmap_xx2[igrp][1][1][iarea] = dcmap_x_WN_rg6[4*iarea+1];
			dcmap_yy2[igrp][1][1][iarea] = dcmap_y_WN_rg6[4*iarea+1];
			dcmap_xx3[igrp][1][1][iarea] = dcmap_x_WN_rg6[4*iarea+2];
			dcmap_yy3[igrp][1][1][iarea] = dcmap_y_WN_rg6[4*iarea+2];
			dcmap_xx4[igrp][1][1][iarea] = dcmap_x_WN_rg6[4*iarea+3];
			dcmap_yy4[igrp][1][1][iarea] = dcmap_y_WN_rg6[4*iarea+3];
		}

		// run group 7
		igrp = 7;
		for (int iarea = 0; iarea < (int)(N_ES_rg7/4.); ++iarea)
		{
			dcmap_xx1[igrp][0][0][iarea] = dcmap_x_ES_rg7[4*iarea];
			dcmap_yy1[igrp][0][0][iarea] = dcmap_y_ES_rg7[4*iarea];
			dcmap_xx2[igrp][0][0][iarea] = dcmap_x_ES_rg7[4*iarea+1];
			dcmap_yy2[igrp][0][0][iarea] = dcmap_y_ES_rg7[4*iarea+1];
			dcmap_xx3[igrp][0][0][iarea] = dcmap_x_ES_rg7[4*iarea+2];
			dcmap_yy3[igrp][0][0][iarea] = dcmap_y_ES_rg7[4*iarea+2];
			dcmap_xx4[igrp][0][0][iarea] = dcmap_x_ES_rg7[4*iarea+3];
			dcmap_yy4[igrp][0][0][iarea] = dcmap_y_ES_rg7[4*iarea+3];
		}
		for (int iarea = 0; iarea < (int)(N_WS_rg7/4.); ++iarea)
		{
			dcmap_xx1[igrp][0][1][iarea] = dcmap_x_WS_rg7[4*iarea];
			dcmap_yy1[igrp][0][1][iarea] = dcmap_y_WS_rg7[4*iarea];
			dcmap_xx2[igrp][0][1][iarea] = dcmap_x_WS_rg7[4*iarea+1];
			dcmap_yy2[igrp][0][1][iarea] = dcmap_y_WS_rg7[4*iarea+1];
			dcmap_xx3[igrp][0][1][iarea] = dcmap_x_WS_rg7[4*iarea+2];
			dcmap_yy3[igrp][0][1][iarea] = dcmap_y_WS_rg7[4*iarea+2];
			dcmap_xx4[igrp][0][1][iarea] = dcmap_x_WS_rg7[4*iarea+3];
			dcmap_yy4[igrp][0][1][iarea] = dcmap_y_WS_rg7[4*iarea+3];
		}
		for (int iarea = 0; iarea < (int)(N_EN_rg7/4.); ++iarea)
		{
			dcmap_xx1[igrp][1][0][iarea] = dcmap_x_EN_rg7[4*iarea];
			dcmap_yy1[igrp][1][0][iarea] = dcmap_y_EN_rg7[4*iarea];
			dcmap_xx2[igrp][1][0][iarea] = dcmap_x_EN_rg7[4*iarea+1];
			dcmap_yy2[igrp][1][0][iarea] = dcmap_y_EN_rg7[4*iarea+1];
			dcmap_xx3[igrp][1][0][iarea] = dcmap_x_EN_rg7[4*iarea+2];
			dcmap_yy3[igrp][1][0][iarea] = dcmap_y_EN_rg7[4*iarea+2];
			dcmap_xx4[igrp][1][0][iarea] = dcmap_x_EN_rg7[4*iarea+3];
			dcmap_yy4[igrp][1][0][iarea] = dcmap_y_EN_rg7[4*iarea+3];
		}
		for (int iarea = 0; iarea < (int)(N_WN_rg7/4.); ++iarea)
		{
			dcmap_xx1[igrp][1][1][iarea] = dcmap_x_WN_rg7[4*iarea];
			dcmap_yy1[igrp][1][1][iarea] = dcmap_y_WN_rg7[4*iarea];
			dcmap_xx2[igrp][1][1][iarea] = dcmap_x_WN_rg7[4*iarea+1];
			dcmap_yy2[igrp][1][1][iarea] = dcmap_y_WN_rg7[4*iarea+1];
			dcmap_xx3[igrp][1][1][iarea] = dcmap_x_WN_rg7[4*iarea+2];
			dcmap_yy3[igrp][1][1][iarea] = dcmap_y_WN_rg7[4*iarea+2];
			dcmap_xx4[igrp][1][1][iarea] = dcmap_x_WN_rg7[4*iarea+3];
			dcmap_yy4[igrp][1][1][iarea] = dcmap_y_WN_rg7[4*iarea+3];
		}

		// run group 8
		igrp = 8;
		for (int iarea = 0; iarea < (int)(N_ES_rg8/4.); ++iarea)
		{
			dcmap_xx1[igrp][0][0][iarea] = dcmap_x_ES_rg8[4*iarea];
			dcmap_yy1[igrp][0][0][iarea] = dcmap_y_ES_rg8[4*iarea];
			dcmap_xx2[igrp][0][0][iarea] = dcmap_x_ES_rg8[4*iarea+1];
			dcmap_yy2[igrp][0][0][iarea] = dcmap_y_ES_rg8[4*iarea+1];
			dcmap_xx3[igrp][0][0][iarea] = dcmap_x_ES_rg8[4*iarea+2];
			dcmap_yy3[igrp][0][0][iarea] = dcmap_y_ES_rg8[4*iarea+2];
			dcmap_xx4[igrp][0][0][iarea] = dcmap_x_ES_rg8[4*iarea+3];
			dcmap_yy4[igrp][0][0][iarea] = dcmap_y_ES_rg8[4*iarea+3];
		}
		for (int iarea = 0; iarea < (int)(N_WS_rg8/4.); ++iarea)
		{
			dcmap_xx1[igrp][0][1][iarea] = dcmap_x_WS_rg8[4*iarea];
			dcmap_yy1[igrp][0][1][iarea] = dcmap_y_WS_rg8[4*iarea];
			dcmap_xx2[igrp][0][1][iarea] = dcmap_x_WS_rg8[4*iarea+1];
			dcmap_yy2[igrp][0][1][iarea] = dcmap_y_WS_rg8[4*iarea+1];
			dcmap_xx3[igrp][0][1][iarea] = dcmap_x_WS_rg8[4*iarea+2];
			dcmap_yy3[igrp][0][1][iarea] = dcmap_y_WS_rg8[4*iarea+2];
			dcmap_xx4[igrp][0][1][iarea] = dcmap_x_WS_rg8[4*iarea+3];
			dcmap_yy4[igrp][0][1][iarea] = dcmap_y_WS_rg8[4*iarea+3];
		}
		for (int iarea = 0; iarea < (int)(N_EN_rg8/4.); ++iarea)
		{
			dcmap_xx1[igrp][1][0][iarea] = dcmap_x_EN_rg8[4*iarea];
			dcmap_yy1[igrp][1][0][iarea] = dcmap_y_EN_rg8[4*iarea];
			dcmap_xx2[igrp][1][0][iarea] = dcmap_x_EN_rg8[4*iarea+1];
			dcmap_yy2[igrp][1][0][iarea] = dcmap_y_EN_rg8[4*iarea+1];
			dcmap_xx3[igrp][1][0][iarea] = dcmap_x_EN_rg8[4*iarea+2];
			dcmap_yy3[igrp][1][0][iarea] = dcmap_y_EN_rg8[4*iarea+2];
			dcmap_xx4[igrp][1][0][iarea] = dcmap_x_EN_rg8[4*iarea+3];
			dcmap_yy4[igrp][1][0][iarea] = dcmap_y_EN_rg8[4*iarea+3];
		}
		for (int iarea = 0; iarea < (int)(N_WN_rg8/4.); ++iarea)
		{
			dcmap_xx1[igrp][1][1][iarea] = dcmap_x_WN_rg8[4*iarea];
			dcmap_yy1[igrp][1][1][iarea] = dcmap_y_WN_rg8[4*iarea];
			dcmap_xx2[igrp][1][1][iarea] = dcmap_x_WN_rg8[4*iarea+1];
			dcmap_yy2[igrp][1][1][iarea] = dcmap_y_WN_rg8[4*iarea+1];
			dcmap_xx3[igrp][1][1][iarea] = dcmap_x_WN_rg8[4*iarea+2];
			dcmap_yy3[igrp][1][1][iarea] = dcmap_y_WN_rg8[4*iarea+2];
			dcmap_xx4[igrp][1][1][iarea] = dcmap_x_WN_rg8[4*iarea+3];
			dcmap_yy4[igrp][1][1][iarea] = dcmap_y_WN_rg8[4*iarea+3];
		}
	}

	bool Run14AuAuCut::left_bound(float x, float y, float xx1, float yy1, float xx2, float yy2)
	{ // bound line defined by (xx1, yy1), (xx2, yy2), check if (x, y) is on the right-hand side of the bound line
		if ( xx1==xx2 && x>xx1) return true;
		else
		{
			float k = (yy2-yy1)/(xx2-xx1); // slope
			if ( k>0 && y<k*(x-xx2)+yy2 ) return true;
			if ( k<0 && y>k*(x-xx2)+yy2 ) return true;
		}
		return false;
	}

	bool Run14AuAuCut::right_bound(float x, float y, float xx1, float yy1, float xx2, float yy2)
	{ // need to also consider slope infinity case (xx1==xx2)
		if ( xx1==xx2 && x<xx1) return true;
		else
		{
			float k = (yy2-yy1)/(xx2-xx1); // slope
			if ( k>0 && y>k*(x-xx2)+yy2 ) return true;
			if ( k<0 && y<k*(x-xx2)+yy2 ) return true;
		}
		return false;
	}

	bool Run14AuAuCut::dead_region(float x, float y, float xx1, float yy1, float xx2, float yy2, float xx3, float yy3, float xx4, float yy4)
	{ // if in dead region, return true
		// alpha cut is equivalent to pt, so the middle region better be kept to keep the large pt 
		if ( xx1<-999 ) return false; // not a dead region
		if ( xx1>-999 && xx1<0 && right_bound(x, y, xx3, yy3, xx4, yy4) ) return true; // only right bound
		if ( xx3>-999 && xx3<0 && left_bound(x, y, xx1, yy1, xx2, yy2) ) return true; // only left bound
		if ( left_bound(x, y, xx1, yy1, xx2, yy2) && right_bound(x, y, xx3, yy3, xx4, yy4) ) return true;
		return false;
	}

	bool Run14AuAuCut::applyEventCut(PHCompositeNode *topNode)
	{
		//===================================================================
		//                      BBCZ trigger selection
		//===================================================================  
		TrigLvl1* _Trig_ptr = findNode::getClass<TrigLvl1>(topNode, "TrigLvl1");
		if ( !_Trig_ptr )
		{
			std::cout << PHWHERE << "can't find TrigLvl1 Node" << std::endl;
			return false; // exit(1);
		}

		int trigscaled_on = _Trig_ptr->get_lvl1_trigscaled_bit(TRIGGERBIT);

		if ( !trigscaled_on ) return false;

		// ZDC coincidence

		PHGlobal* phg = findNode::getClass<PHGlobal>(topNode,"PHGlobal");
		if( !phg )
		{
			std::cout<<"can't find PHGlobal "<<std::endl;
			return false;//exit(1);
		} 
		// float zdc1 = phg->getZdcEnergyN();
		// float zdc2 = phg->getZdcEnergyS();
		// float zdcz = phg->getZdcZVertex();
		// bool isZDCOK = (zdc1>0 && zdc2>0 && zdcz > -9000);
		// if ( !isZDCOK ) return false;

		//float cent = phg->getCentrality();
		//if(cent < 60 || cent > 93) return false;

		return true;
	}

	bool Run14AuAuCut::applySingleCut(PHCentralTrack* d_trk, int itrk)
	{
		// find out running mode
		recoConsts* rc =  recoConsts::instance();
		int mode = rc->get_IntFlag("RD_TO_MC");
		int run_num = rc->get_IntFlag("RUNNUMBER");

		double px = d_trk->get_px(itrk);
		double py = d_trk->get_py(itrk);
		double pz = d_trk->get_pz(itrk);
		double ecore = d_trk->get_ecore(itrk);
		double p = sqrt( px*px + py*py + pz*pz );
		double pT = sqrt(px*px + py*py);
		int sect = -9999;
		d_trk->get_dcarm(itrk) == 0 ? sect = 7 - d_trk->get_sect(itrk) : sect = d_trk->get_sect(itrk);
		double dep = -9999;
		// if not real data, cannnot use get_dep()
		if ( mode!=0 ) dep = (ecore/p - get_eoverp_mean(sect, pT))/get_eoverp_sigma(sect, pT);
		else dep = d_trk->get_dep(itrk);

		bool pass_quality0 = true, pass_quality1 = true, pass_quality2 = true;
		if ( QUALITY[0]>-99 && d_trk->get_quality(itrk)!=QUALITY[0] ) pass_quality0 = false;
		if ( QUALITY[1]>-99 && d_trk->get_quality(itrk)!=QUALITY[1] ) pass_quality1 = false;
		if ( QUALITY[2]>-99 && d_trk->get_quality(itrk)!=QUALITY[2] ) pass_quality2 = false;
		if ( !pass_quality0 && !pass_quality1 && !pass_quality2 ) return false;

		if ( Z_GLOBAL>-99 && fabs(d_trk->get_zed(itrk))>=Z_GLOBAL ) return false;

		if ( E_PT>-99 && pT<=E_PT ) return false;
		if ( N0>-99 && d_trk->get_n0(itrk)<=N0 ) return false;
		if ( DISP>-99 && d_trk->get_disp(itrk)>=DISP ) return false;
		if ( CHI2_NPE0>-99 && (d_trk->get_chi2(itrk)/d_trk->get_npe0(itrk))>=CHI2_NPE0 ) return false;

		if ( EMCDPHI>-99 && fabs(d_trk->get_emcdphi(itrk))>=EMCDPHI ) return false;
		if ( EMCDZ>-99 && fabs(d_trk->get_emcdz(itrk))>=EMCDZ ) return false;
		if ( EMCSDPHI>-99 && fabs(d_trk->get_emcsdphi(itrk))>=EMCSDPHI ) return false; // warning: should use get_emcsdphi_e instead of get_emcsdphi
		if ( EMCSDZ>-99 && fabs(d_trk->get_emcsdz(itrk))>=EMCSDZ ) return false; // warning: should use get_emcsdz_e instead of get_emcsdz
		if ( PROB>-99 && d_trk->get_prob(itrk)<=PROB ) return false;
		if ( EOVERP>-99 && ecore/p<=EOVERP ) return false;
		if ( DEP[0]>-99 && dep<=DEP[0] ) return false;
		if ( DEP[1]>-99 && dep>=DEP[1] ) return false;

		if ( DC_DEADMAP )
		{
			int run_grp = get_rungroup(run_num);
			int side    = d_trk->get_dcside(itrk);
			int arm     = d_trk->get_dcarm(itrk);
			float board = get_board( d_trk->get_phi(itrk) );
			float alpha = d_trk->get_alpha(itrk);
			for (int iarea = 0; iarea < MAX_DEAD_AREA; ++iarea)
			{
				if ( dead_region(board, alpha, dcmap_xx1[run_grp][side][arm][iarea], dcmap_yy1[run_grp][side][arm][iarea], dcmap_xx2[run_grp][side][arm][iarea], dcmap_yy2[run_grp][side][arm][iarea], dcmap_xx3[run_grp][side][arm][iarea], dcmap_yy3[run_grp][side][arm][iarea], dcmap_xx4[run_grp][side][arm][iarea], dcmap_yy4[run_grp][side][arm][iarea]) )
				{
					// cout<<"side "<<side<<" arm "<<arm<<" board "<<board<<" alpha "<<alpha<<" is in dead area "<<iarea<<endl;
					return false;
				}
			}
		}

		return true;
	}

	bool Run14AuAuCut::applyClusterCut(emcClusterContent* emc)
	{
		// chi2 cut
		if ( EMC_CHI2>-99 && !(emc->chi2()<EMC_CHI2) ) return false;

		// ecore cut
		if ( EMC_ECORE>-99 && !(emc->ecore()>EMC_ECORE) ) return false;

		// stoch2 cut
		if ( EMC_STOCH2>-99 && !(get_stoch2(emc->ecore(), emc->ecent(), emc->chi2())>EMC_STOCH2) ) return false;

		// emc dead maps
		int sector = -9999;
		emc->arm() == 0 ? sector = emc->sector() : sector = 7 - emc->sector();
		int y = emc->iypos();
		int z = emc->izpos();

		// at the edges 
		if ( EMC_DEADMAP && (y==0 || z==0) ) return false;
		if ( EMC_DEADMAP && sector < 6 && ( y == 35 || z == 71) ) return false;
		if ( EMC_DEADMAP && sector > 5 && ( y == 47 || z == 95) ) return false;
		// within 3x3 region of the hot/cold tower 
		if ( EMC_DEADMAP && (EMCMAP[sector][y-1][z-1] || EMCMAP[sector][y][z-1] || EMCMAP[sector][y+1][z-1] || EMCMAP[sector][y-1][z] || EMCMAP[sector][y][z] || EMCMAP[sector][y+1][z] || EMCMAP[sector][y-1][z+1] || EMCMAP[sector][y][z+1] || EMCMAP[sector][y+1][z+1]) ) return false;

		return true;
	}

}
