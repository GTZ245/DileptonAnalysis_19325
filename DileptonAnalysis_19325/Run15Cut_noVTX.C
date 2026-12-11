#include <RVersion.h>
#include <TRandom.h>
#include <TDirectory.h>
#include <TProcessID.h>
#include <TLorentzVector.h>
#include <TVector3.h>
#include <TString.h>
#include "TFile.h"

//Global Includes
#include "phool.h"
#include "getClass.h"
#include "recoConsts.h"
#include "Fun4AllServer.h"
#include "Fun4AllReturnCodes.h"

//Event Includes
#include "PHCompositeNode.h"
#include "PHGlobal.h"
#include "PHSnglCentralTrack.h"
#include "utiCentrality.h"
#include "TrigLvl1.h"
#include "TriggerHelper.h"
#include "RunHeader.h"

//Track Includes
#include "PHCentralTrack.h"
#include "PHCentralTrackv24.h"

//EMCal includes
#include "emcClusterContent.h"
#include "ErtOut.h"

#include "MyEvent.h"
#include "MyCut.h"
#include "Run15Cut_noVTX.h"

#include "TOAD.h"
#include <iostream>
#include <fstream>

static const double Me = 0.000510998918;  // Particle Data Group 7-25-2004
static const double Me2 = Me*Me;
static const double c = 299792458;

ClassImp(DileptonAnalysis::Run15Cut_noVTX)

using namespace DileptonAnalysis;

namespace DileptonAnalysis
{
    
    double Run15Cut_noVTX::get_eoverp_mean_pp200(int sect, double pt)
    { // should match the master recalibrator
        if (sect<0 || sect>7) return -9999;
        if (pt > 6.0) pt = 6.0;

        float eoverp_mean[8][5];

        eoverp_mean[0][0] = 0.968466;
        eoverp_mean[0][1] = -0.488631;
        eoverp_mean[0][2] = 0.302888;
        eoverp_mean[1][0] = 0.950315;
        eoverp_mean[1][1] = -0.465424;
        eoverp_mean[1][2] = 0.343729;
        eoverp_mean[2][0] = 0.961587;
        eoverp_mean[2][1] = -0.257994;
        eoverp_mean[2][2] = 0.234936;
        eoverp_mean[3][0] = 0.975431;
        eoverp_mean[3][1] = -0.549185;
        eoverp_mean[3][2] = 0.347758;
        eoverp_mean[4][0] = 0.976488;
        eoverp_mean[4][1] = -0.341254;
        eoverp_mean[4][2] = 0.287522;
        eoverp_mean[5][0] = 0.973269;
        eoverp_mean[5][1] = -0.367631;
        eoverp_mean[5][2] = 0.259541;
        eoverp_mean[6][0] = -2563.24;
        eoverp_mean[6][1] = 97281.6;
        eoverp_mean[6][2] = 192309;
        eoverp_mean[6][3] = 116836;
        eoverp_mean[6][4] = 188461;
        eoverp_mean[7][0] = 3452.68;
        eoverp_mean[7][1] = -59827.5;
        eoverp_mean[7][2] = 430994;
        eoverp_mean[7][3] = -34120.6;
        eoverp_mean[7][4] = 429441;

        if (sect<6)
        { // PbSc
	  return eoverp_mean[sect][0]*pow(1+exp((eoverp_mean[sect][1]-pt)/eoverp_mean[sect][2]),-1);
        }
//        else
	return (eoverp_mean[sect][0]+eoverp_mean[sect][1]*pt+eoverp_mean[sect][2]*pt*pt)/(1+eoverp_mean[sect][3]*pt+eoverp_mean[sect][4]*pt*pt);
    }
    
    double Run15Cut_noVTX::get_eoverp_sigma_pp200(int sect, double pt)
    { // should match the master recalibrator
        if (sect<0 || sect>7) return -9999;
        if (pt > 6.0) pt = 6.0;

        float eoverp_sigma[8][5];

        eoverp_sigma[0][0] = 0.0866564;
        eoverp_sigma[0][1] = -0.0253035;
        eoverp_sigma[0][2] = 0.0861364;
        eoverp_sigma[0][3] = 0.776471;
        eoverp_sigma[0][4] = -0.00227853;
        eoverp_sigma[1][0] = 0.0876133;
        eoverp_sigma[1][1] = -0.0322634;
        eoverp_sigma[1][2] = 0.105047;
        eoverp_sigma[1][3] = 0.801533;
        eoverp_sigma[1][4] = -0.00474411;
        eoverp_sigma[2][0] = 0.101487;
        eoverp_sigma[2][1] = -0.00297292;
        eoverp_sigma[2][2] = 0.0538483;
        eoverp_sigma[2][3] = 0.750493;
        eoverp_sigma[2][4] = 0.00161079;
        eoverp_sigma[3][0] = 0.123447;
        eoverp_sigma[3][1] = -0.0537404;
        eoverp_sigma[3][2] = 0.143088;
        eoverp_sigma[3][3] = 0.568918;
        eoverp_sigma[3][4] = -0.0119736;
        eoverp_sigma[4][0] = 0.140534;
        eoverp_sigma[4][1] = -0.0404182;
        eoverp_sigma[4][2] = 0.0976491;
        eoverp_sigma[4][3] = 0.552;
        eoverp_sigma[4][4] = -0.00460935;
        eoverp_sigma[5][0] = 0.131872;
        eoverp_sigma[5][1] = -0.0184679;
        eoverp_sigma[5][2] = 0.108032;
        eoverp_sigma[5][3] = 0.52729;
        eoverp_sigma[5][4] = -0.00154906;
        eoverp_sigma[6][0] = 0.0767283;
        eoverp_sigma[6][1] = -0.0238108;
        eoverp_sigma[6][2] = 0.0748722;
        eoverp_sigma[6][3] = 0.883945;
        eoverp_sigma[6][4] = -0.00200491;
        eoverp_sigma[7][0] = 0.0827799;
        eoverp_sigma[7][1] = -0.0170214;
        eoverp_sigma[7][2] = 0.0579098;
        eoverp_sigma[7][3] = 0.886711;
        eoverp_sigma[7][4] = 0.000126804;

        return (eoverp_sigma[sect][3]*sqrt((eoverp_sigma[sect][0]/sqrt(pt)*eoverp_sigma[sect][0]/sqrt(pt)) + (eoverp_sigma[sect][1]*pt*eoverp_sigma[sect][1]*pt) + eoverp_sigma[sect][4]*pt + eoverp_sigma[sect][2]*eoverp_sigma[sect][2]));
    }

    double Run15Cut_noVTX::get_eoverp_mean_pAu200(int sect, double pt)
    { // should match the master recalibrator
        if (sect<0 || sect>7) return -9999;
        if (pt > 6.0) pt = 6.0;

        float eoverp_mean[8][5];

        eoverp_mean[0][0] = 0.959175;
        eoverp_mean[0][1] = -0.41297;
        eoverp_mean[0][2] = 0.268558;
        eoverp_mean[1][0] = 0.947827;
        eoverp_mean[1][1] = -0.492482;
        eoverp_mean[1][2] = 0.364153;
        eoverp_mean[2][0] = 0.948119;
        eoverp_mean[2][1] = -0.239163;
        eoverp_mean[2][2] = 0.210123;
        eoverp_mean[3][0] = 0.97332;
        eoverp_mean[3][1] = -0.624062;
        eoverp_mean[3][2] = 0.373415;
        eoverp_mean[4][0] = 0.974134;
        eoverp_mean[4][1] = -0.380028;
        eoverp_mean[4][2] = 0.300226;
        eoverp_mean[5][0] = 0.974734;
        eoverp_mean[5][1] = -0.481462;
        eoverp_mean[5][2] = 0.305655;
        eoverp_mean[6][0] = -2431.64;
        eoverp_mean[6][1] = 93348.7;
        eoverp_mean[6][2] = 123774;
        eoverp_mean[6][3] = 109094;
        eoverp_mean[6][4] = 120494;
        eoverp_mean[7][0] = 1800.27;
        eoverp_mean[7][1] = -17849.5;
        eoverp_mean[7][2] = 324468;
        eoverp_mean[7][3] = 3057.17;
        eoverp_mean[7][4] = 324202;

        if (sect<6)
        { // PbSc
	  return eoverp_mean[sect][0]*pow(1+exp((eoverp_mean[sect][1]-pt)/eoverp_mean[sect][2]),-1);
        }
	return (eoverp_mean[sect][0]+eoverp_mean[sect][1]*pt+eoverp_mean[sect][2]*pt*pt)/(1+eoverp_mean[sect][3]*pt+eoverp_mean[sect][4]*pt*pt);
    }
    
    double Run15Cut_noVTX::get_eoverp_sigma_pAu200(int sect, double pt)
    { // should match the master recalibrator
        if (sect<0 || sect>7) return -9999;
        if (pt > 6.0) pt = 6.0;

        float eoverp_sigma[8][5];

        eoverp_sigma[0][0] = 0.0739322;
        eoverp_sigma[0][1] = 0.0266059;
        eoverp_sigma[0][2] = 0.0788912;
        eoverp_sigma[0][3] = 0.894729;
        eoverp_sigma[0][4] = -0.00225906;
        eoverp_sigma[1][0] = 0.0773757;
        eoverp_sigma[1][1] = 0.0186956;
        eoverp_sigma[1][2] = 0.0862403;
        eoverp_sigma[1][3] = 0.923407;
        eoverp_sigma[1][4] = -0.00187114;
        eoverp_sigma[2][0] = 0.0865069;
        eoverp_sigma[2][1] = -5.71701e-07;
        eoverp_sigma[2][2] = 0.0413813;
        eoverp_sigma[2][3] = 0.885618;
        eoverp_sigma[2][4] = 0.00280996;
        eoverp_sigma[3][0] = 0.0827776;
        eoverp_sigma[3][1] = -0.030406;
        eoverp_sigma[3][2] = 0.0906865;
        eoverp_sigma[3][3] = 0.833176;
        eoverp_sigma[3][4] = -0.00378547;
        eoverp_sigma[4][0] = 0.0935907;
        eoverp_sigma[4][1] = -0.0220805;
        eoverp_sigma[4][2] = 0.0630861;
        eoverp_sigma[4][3] = 0.82702;
        eoverp_sigma[4][4] = -0.00163898;
        eoverp_sigma[5][0] = 0.0859492;
        eoverp_sigma[5][1] = 0.0207722;
        eoverp_sigma[5][2] = 0.081675;
        eoverp_sigma[5][3] = 0.780712;
        eoverp_sigma[5][4] = -0.00201858;
        eoverp_sigma[6][0] = 0.0866864;
        eoverp_sigma[6][1] = -0.028908;
        eoverp_sigma[6][2] = 0.0857702;
        eoverp_sigma[6][3] = 0.784602;
        eoverp_sigma[6][4] = -0.003039;
        eoverp_sigma[7][0] = 0.0960169;
        eoverp_sigma[7][1] = -5.77106e-07;
        eoverp_sigma[7][2] = 0.063314;
        eoverp_sigma[7][3] = 0.774732;
        eoverp_sigma[7][4] = 0.000980374;

        return (eoverp_sigma[sect][3]*sqrt((eoverp_sigma[sect][0]/sqrt(pt)*eoverp_sigma[sect][0]/sqrt(pt)) + (eoverp_sigma[sect][1]*pt*eoverp_sigma[sect][1]*pt) + eoverp_sigma[sect][4]*pt + eoverp_sigma[sect][2]*eoverp_sigma[sect][2]));
    }


    double Run15Cut_noVTX::get_eoverp_mean_sim(int sect, double pt)
    { // should match the master recalibrator
        if (sect<0 || sect>7) return -9999;
        if (pt > 6.0) pt = 6.0;

        float eoverp_mean[8][5];

        eoverp_mean[0][0] = 0.959175;
        eoverp_mean[0][1] = -0.41297;
        eoverp_mean[0][2] = 0.268558;
        eoverp_mean[1][0] = 0.947827;
        eoverp_mean[1][1] = -0.492482;
        eoverp_mean[1][2] = 0.364153;
        eoverp_mean[2][0] = 0.948119;
        eoverp_mean[2][1] = -0.239163;
        eoverp_mean[2][2] = 0.210123;
        eoverp_mean[3][0] = 0.97332;
        eoverp_mean[3][1] = -0.624062;
        eoverp_mean[3][2] = 0.373415;
        eoverp_mean[4][0] = 0.974134;
        eoverp_mean[4][1] = -0.380028;
        eoverp_mean[4][2] = 0.300226;
        eoverp_mean[5][0] = 0.974734;
        eoverp_mean[5][1] = -0.481462;
        eoverp_mean[5][2] = 0.305655;
        eoverp_mean[6][0] = -2431.64;
        eoverp_mean[6][1] = 93348.7;
        eoverp_mean[6][2] = 123774;
        eoverp_mean[6][3] = 109094;
        eoverp_mean[6][4] = 120494;
        eoverp_mean[7][0] = 1800.27;
        eoverp_mean[7][1] = -17849.5;
        eoverp_mean[7][2] = 324468;
        eoverp_mean[7][3] = 3057.17;
        eoverp_mean[7][4] = 324202;

        if (sect<6)
        { // PbSc
	  return eoverp_mean[sect][0]*pow(1+exp((eoverp_mean[sect][1]-pt)/eoverp_mean[sect][2]),-1);
        }
//        else
	return (eoverp_mean[sect][0]+eoverp_mean[sect][1]*pt+eoverp_mean[sect][2]*pt*pt)/(1+eoverp_mean[sect][3]*pt+eoverp_mean[sect][4]*pt*pt);
    }
    
    double Run15Cut_noVTX::get_eoverp_sigma_sim(int sect, double pt)
    { // should match the master recalibrator
        if (sect<0 || sect>7) return -9999;
        if (pt > 6.0) pt = 6.0;

        float eoverp_sigma[8][5];

        eoverp_sigma[0][0] = 0.0739322;
        eoverp_sigma[0][1] = 0.0266059;
        eoverp_sigma[0][2] = 0.0788912;
        eoverp_sigma[0][3] = 0.894729;
        eoverp_sigma[0][4] = -0.00225906;
        eoverp_sigma[1][0] = 0.0773757;
        eoverp_sigma[1][1] = 0.0186956;
        eoverp_sigma[1][2] = 0.0862403;
        eoverp_sigma[1][3] = 0.923407;
        eoverp_sigma[1][4] = -0.00187114;
        eoverp_sigma[2][0] = 0.0865069;
        eoverp_sigma[2][1] = -5.71701e-07;
        eoverp_sigma[2][2] = 0.0413813;
        eoverp_sigma[2][3] = 0.885618;
        eoverp_sigma[2][4] = 0.00280996;
        eoverp_sigma[3][0] = 0.0827776;
        eoverp_sigma[3][1] = -0.030406;
        eoverp_sigma[3][2] = 0.0906865;
        eoverp_sigma[3][3] = 0.833176;
        eoverp_sigma[3][4] = -0.00378547;
        eoverp_sigma[4][0] = 0.0935907;
        eoverp_sigma[4][1] = -0.0220805;
        eoverp_sigma[4][2] = 0.0630861;
        eoverp_sigma[4][3] = 0.82702;
        eoverp_sigma[4][4] = -0.00163898;
        eoverp_sigma[5][0] = 0.0859492;
        eoverp_sigma[5][1] = 0.0207722;
        eoverp_sigma[5][2] = 0.081675;
        eoverp_sigma[5][3] = 0.780712;
        eoverp_sigma[5][4] = -0.00201858;
        eoverp_sigma[6][0] = 0.0866864;
        eoverp_sigma[6][1] = -0.028908;
        eoverp_sigma[6][2] = 0.0857702;
        eoverp_sigma[6][3] = 0.784602;
        eoverp_sigma[6][4] = -0.003039;
        eoverp_sigma[7][0] = 0.0960169;
        eoverp_sigma[7][1] = -5.77106e-07;
        eoverp_sigma[7][2] = 0.063314;
        eoverp_sigma[7][3] = 0.774732;
        eoverp_sigma[7][4] = 0.000980374;

        return (eoverp_sigma[sect][3]*sqrt((eoverp_sigma[sect][0]/sqrt(pt)*eoverp_sigma[sect][0]/sqrt(pt)) + (eoverp_sigma[sect][1]*pt*eoverp_sigma[sect][1]*pt) + eoverp_sigma[sect][4]*pt + eoverp_sigma[sect][2]*eoverp_sigma[sect][2]));
    }    

    double Run15Cut_noVTX::get_emcdphi_mean_data(int charge, int sect, double zed, double pt)
    { // should match the master recalibrator
      if (sect<0 || sect>7) return -9999;

      if (pt > 1.0) pt = 1.0;

        double emcdphi_mean_p0[8][2][4] = {0};
        double emcdphi_mean_p1[8][2][4] = {0};
        double emcdphi_mean_p2[8][2][4] = {0};

        emcdphi_mean_p0[0][0][0] = -0.00420545;
        emcdphi_mean_p0[0][0][1] = -0.00159967;
        emcdphi_mean_p0[0][0][2] = -9.86144e-05;
        emcdphi_mean_p0[0][0][3] = 1.28662e-05;
        emcdphi_mean_p0[0][1][0] = -0.00224946;
        emcdphi_mean_p0[0][1][1] = 0.00179501;
        emcdphi_mean_p0[0][1][2] = 0.000113298;
        emcdphi_mean_p0[0][1][3] = -1.5518e-05;
        emcdphi_mean_p0[1][0][0] = -0.00333729;
        emcdphi_mean_p0[1][0][1] = -0.00123767;
        emcdphi_mean_p0[1][0][2] = -0.000701972;
        emcdphi_mean_p0[1][0][3] = 0.000138454;
        emcdphi_mean_p0[1][1][0] = -0.00288967;
        emcdphi_mean_p0[1][1][1] = 0.00414276;
        emcdphi_mean_p0[1][1][2] = -0.000974338;
        emcdphi_mean_p0[1][1][3] = 0.000125406;
        emcdphi_mean_p0[2][0][0] = -0.00210001;
        emcdphi_mean_p0[2][0][1] = -0.00266184;
        emcdphi_mean_p0[2][0][2] = 0.000289381;
        emcdphi_mean_p0[2][0][3] = -6.84251e-05;
        emcdphi_mean_p0[2][1][0] = -0.00143428;
        emcdphi_mean_p0[2][1][1] = 0.00236851;
        emcdphi_mean_p0[2][1][2] = -0.000102192;
        emcdphi_mean_p0[2][1][3] = 1.29278e-05;
        emcdphi_mean_p0[3][0][0] = 0.000173796;
        emcdphi_mean_p0[3][0][1] = -0.00407049;
        emcdphi_mean_p0[3][0][2] = 0.00036711;
        emcdphi_mean_p0[3][0][3] = -1.84165e-05;
        emcdphi_mean_p0[3][1][0] = -0.00056394;
        emcdphi_mean_p0[3][1][1] = 0.0029141;
        emcdphi_mean_p0[3][1][2] = -0.000131964;
        emcdphi_mean_p0[3][1][3] = -1.17164e-05;
        emcdphi_mean_p0[4][0][0] = 0.0024989;
        emcdphi_mean_p0[4][0][1] = -0.00188944;
        emcdphi_mean_p0[4][0][2] = -7.78135e-05;
        emcdphi_mean_p0[4][0][3] = 7.54118e-06;
        emcdphi_mean_p0[4][1][0] = 0.00368414;
        emcdphi_mean_p0[4][1][1] = 0.0018547;
        emcdphi_mean_p0[4][1][2] = 0.000771497;
        emcdphi_mean_p0[4][1][3] = -0.000154051;
        emcdphi_mean_p0[5][0][0] = 0.00151344;
        emcdphi_mean_p0[5][0][1] = -0.0028642;
        emcdphi_mean_p0[5][0][2] = 0.000213349;
        emcdphi_mean_p0[5][0][3] = -1.94899e-05;
        emcdphi_mean_p0[5][1][0] = 0.00153239;
        emcdphi_mean_p0[5][1][1] = 0.00307407;
        emcdphi_mean_p0[5][1][2] = -0.000511194;
        emcdphi_mean_p0[5][1][3] = 8.57249e-05;
        emcdphi_mean_p0[6][0][0] = 0.00136208;
        emcdphi_mean_p0[6][0][1] = -0.00539072;
        emcdphi_mean_p0[6][0][2] = 0.000482085;
        emcdphi_mean_p0[6][0][3] = -7.53374e-05;
        emcdphi_mean_p0[6][1][0] = 0.00237884;
        emcdphi_mean_p0[6][1][1] = 0.00460361;
        emcdphi_mean_p0[6][1][2] = 5.69996e-05;
        emcdphi_mean_p0[6][1][3] = -2.68063e-05;
        emcdphi_mean_p0[7][0][0] = -0.000139332;
        emcdphi_mean_p0[7][0][1] = -0.00448136;
        emcdphi_mean_p0[7][0][2] = 5.99201e-05;
        emcdphi_mean_p0[7][0][3] = 7.01746e-06;
        emcdphi_mean_p0[7][1][0] = 0.000690879;
        emcdphi_mean_p0[7][1][1] = 0.00492958;
        emcdphi_mean_p0[7][1][2] = -0.000221779;
        emcdphi_mean_p0[7][1][3] = 2.23557e-05;
        emcdphi_mean_p1[0][0][0] = 1.68455e-05;
        emcdphi_mean_p1[0][0][1] = -8.0397e-06;
        emcdphi_mean_p1[0][0][2] = 4.46029e-06;
        emcdphi_mean_p1[0][0][3] = -7.32848e-07;
        emcdphi_mean_p1[0][1][0] = 1.3224e-05;
        emcdphi_mean_p1[0][1][1] = -4.9792e-06;
        emcdphi_mean_p1[0][1][2] = 7.41521e-08;
        emcdphi_mean_p1[0][1][3] = 7.68609e-08;
        emcdphi_mean_p1[1][0][0] = -1.62082e-06;
        emcdphi_mean_p1[1][0][1] = 4.29201e-06;
        emcdphi_mean_p1[1][0][2] = -2.13415e-06;
        emcdphi_mean_p1[1][0][3] = 3.48988e-07;
        emcdphi_mean_p1[1][1][0] = 4.34422e-06;
        emcdphi_mean_p1[1][1][1] = -1.07628e-05;
        emcdphi_mean_p1[1][1][2] = 3.59979e-06;
        emcdphi_mean_p1[1][1][3] = -4.16838e-07;
        emcdphi_mean_p1[2][0][0] = -5.02394e-06;
        emcdphi_mean_p1[2][0][1] = -9.48476e-06;
        emcdphi_mean_p1[2][0][2] = 6.42794e-06;
        emcdphi_mean_p1[2][0][3] = -1.03056e-06;
        emcdphi_mean_p1[2][1][0] = -8.12137e-06;
        emcdphi_mean_p1[2][1][1] = 3.32819e-07;
        emcdphi_mean_p1[2][1][2] = -6.3842e-07;
        emcdphi_mean_p1[2][1][3] = 1.48738e-07;
        emcdphi_mean_p1[3][0][0] = -3.5495e-05;
        emcdphi_mean_p1[3][0][1] = 3.00075e-05;
        emcdphi_mean_p1[3][0][2] = -1.2517e-05;
        emcdphi_mean_p1[3][0][3] = 1.70326e-06;
        emcdphi_mean_p1[3][1][0] = -1.08878e-05;
        emcdphi_mean_p1[3][1][1] = -1.08205e-05;
        emcdphi_mean_p1[3][1][2] = 6.90475e-06;
        emcdphi_mean_p1[3][1][3] = -1.29883e-06;
        emcdphi_mean_p1[4][0][0] = 4.2544e-06;
        emcdphi_mean_p1[4][0][1] = 1.04641e-05;
        emcdphi_mean_p1[4][0][2] = -6.37741e-06;
        emcdphi_mean_p1[4][0][3] = 1.00347e-06;
        emcdphi_mean_p1[4][1][0] = 8.88076e-06;
        emcdphi_mean_p1[4][1][1] = 4.58973e-06;
        emcdphi_mean_p1[4][1][2] = -3.50116e-06;
        emcdphi_mean_p1[4][1][3] = 5.53718e-07;
        emcdphi_mean_p1[5][0][0] = 3.888e-06;
        emcdphi_mean_p1[5][0][1] = 4.30081e-06;
        emcdphi_mean_p1[5][0][2] = -1.68681e-06;
        emcdphi_mean_p1[5][0][3] = 2.95114e-07;
        emcdphi_mean_p1[5][1][0] = 9.57414e-06;
        emcdphi_mean_p1[5][1][1] = -4.77291e-06;
        emcdphi_mean_p1[5][1][2] = 1.29574e-06;
        emcdphi_mean_p1[5][1][3] = -2.75471e-07;
        emcdphi_mean_p1[6][0][0] = 5.80748e-06;
        emcdphi_mean_p1[6][0][1] = -1.83844e-06;
        emcdphi_mean_p1[6][0][2] = -2.90234e-07;
        emcdphi_mean_p1[6][0][3] = 3.88196e-07;
        emcdphi_mean_p1[6][1][0] = 3.90958e-06;
        emcdphi_mean_p1[6][1][1] = -5.78784e-06;
        emcdphi_mean_p1[6][1][2] = 3.66388e-06;
        emcdphi_mean_p1[6][1][3] = -6.94774e-07;
        emcdphi_mean_p1[7][0][0] = -1.6536e-06;
        emcdphi_mean_p1[7][0][1] = 4.27316e-06;
        emcdphi_mean_p1[7][0][2] = -2.78542e-06;
        emcdphi_mean_p1[7][0][3] = 6.62539e-07;
        emcdphi_mean_p1[7][1][0] = -5.2693e-06;
        emcdphi_mean_p1[7][1][1] = 9.14205e-06;
        emcdphi_mean_p1[7][1][2] = -5.42422e-06;
        emcdphi_mean_p1[7][1][3] = 5.95104e-07;
        emcdphi_mean_p2[0][0][0] = 2.38812e-07;
        emcdphi_mean_p2[0][0][1] = -4.00552e-07;
        emcdphi_mean_p2[0][0][2] = 3.36951e-07;
        emcdphi_mean_p2[0][0][3] = 1.81942e-08;
        emcdphi_mean_p2[0][1][0] = 7.24726e-07;
        emcdphi_mean_p2[0][1][1] = -1.55156e-06;
        emcdphi_mean_p2[0][1][2] = 7.53563e-07;
        emcdphi_mean_p2[0][1][3] = -1.97736e-07;
        emcdphi_mean_p2[1][0][0] = 3.0115e-07;
        emcdphi_mean_p2[1][0][1] = -5.24952e-07;
        emcdphi_mean_p2[1][0][2] = 3.83232e-07;
        emcdphi_mean_p2[1][0][3] = 1.47075e-08;
        emcdphi_mean_p2[1][1][0] = 3.04765e-08;
        emcdphi_mean_p2[1][1][1] = -3.68278e-07;
        emcdphi_mean_p2[1][1][2] = 7.97979e-08;
        emcdphi_mean_p2[1][1][3] = -8.22742e-08;
        emcdphi_mean_p2[2][0][0] = -2.44752e-07;
        emcdphi_mean_p2[2][0][1] = 5.56051e-07;
        emcdphi_mean_p2[2][0][2] = -2.7297e-07;
        emcdphi_mean_p2[2][0][3] = 1.41341e-07;
        emcdphi_mean_p2[2][1][0] = 2.86632e-07;
        emcdphi_mean_p2[2][1][1] = -8.04839e-07;
        emcdphi_mean_p2[2][1][2] = 2.81046e-07;
        emcdphi_mean_p2[2][1][3] = -1.11023e-07;
        emcdphi_mean_p2[3][0][0] = 1.82848e-07;
        emcdphi_mean_p2[3][0][1] = -3.94391e-07;
        emcdphi_mean_p2[3][0][2] = 5.2899e-07;
        emcdphi_mean_p2[3][0][3] = -1.80549e-08;
        emcdphi_mean_p2[3][1][0] = -1.3532e-07;
        emcdphi_mean_p2[3][1][1] = 6.92053e-08;
        emcdphi_mean_p2[3][1][2] = -1.80896e-07;
        emcdphi_mean_p2[3][1][3] = -4.10892e-08;
        emcdphi_mean_p2[4][0][0] = -1.99415e-07;
        emcdphi_mean_p2[4][0][1] = 6.56889e-07;
        emcdphi_mean_p2[4][0][2] = -2.63253e-07;
        emcdphi_mean_p2[4][0][3] = 1.2461e-07;
        emcdphi_mean_p2[4][1][0] = -3.72312e-07;
        emcdphi_mean_p2[4][1][1] = 6.81403e-07;
        emcdphi_mean_p2[4][1][2] = -6.65566e-07;
        emcdphi_mean_p2[4][1][3] = 3.96831e-08;
        emcdphi_mean_p2[5][0][0] = -9.03763e-08;
        emcdphi_mean_p2[5][0][1] = 4.38234e-07;
        emcdphi_mean_p2[5][0][2] = -1.10835e-07;
        emcdphi_mean_p2[5][0][3] = 9.45593e-08;
        emcdphi_mean_p2[5][1][0] = 3.53131e-07;
        emcdphi_mean_p2[5][1][1] = -7.89295e-07;
        emcdphi_mean_p2[5][1][2] = 3.50726e-07;
        emcdphi_mean_p2[5][1][3] = -1.43279e-07;
        emcdphi_mean_p2[6][0][0] = -2.81193e-07;
        emcdphi_mean_p2[6][0][1] = 7.50436e-07;
        emcdphi_mean_p2[6][0][2] = -2.93449e-07;
        emcdphi_mean_p2[6][0][3] = 1.282e-07;
        emcdphi_mean_p2[6][1][0] = 4.66437e-08;
        emcdphi_mean_p2[6][1][1] = -3.29643e-07;
        emcdphi_mean_p2[6][1][2] = 1.11206e-07;
        emcdphi_mean_p2[6][1][3] = -1.06825e-07;
        emcdphi_mean_p2[7][0][0] = -2.86795e-07;
        emcdphi_mean_p2[7][0][1] = 7.45186e-07;
        emcdphi_mean_p2[7][0][2] = -3.26839e-07;
        emcdphi_mean_p2[7][0][3] = 1.3364e-07;
        emcdphi_mean_p2[7][1][0] = 2.6466e-07;
        emcdphi_mean_p2[7][1][1] = -6.63078e-07;
        emcdphi_mean_p2[7][1][2] = 2.98491e-07;
        emcdphi_mean_p2[7][1][3] = -1.3324e-07;

        int ichargebin = 0;
        if (charge==1) ichargebin = 1;
        double p0 = emcdphi_mean_p0[sect][ichargebin][0]+emcdphi_mean_p0[sect][ichargebin][1]/pt+emcdphi_mean_p0[sect][ichargebin][2]/(pt*pt)+emcdphi_mean_p0[sect][ichargebin][3]/(pt*pt*pt);
        double p1 = emcdphi_mean_p1[sect][ichargebin][0]+emcdphi_mean_p1[sect][ichargebin][1]/pt+emcdphi_mean_p1[sect][ichargebin][2]/(pt*pt)+emcdphi_mean_p1[sect][ichargebin][3]/(pt*pt*pt);
        double p2 = emcdphi_mean_p2[sect][ichargebin][0]+emcdphi_mean_p2[sect][ichargebin][1]/pt+emcdphi_mean_p2[sect][ichargebin][2]/(pt*pt)+emcdphi_mean_p2[sect][ichargebin][3]/(pt*pt*pt);

        return p0+p1*zed+p2*zed*zed;

    }


    double Run15Cut_noVTX::get_emcdphi_sigma_data(int charge, int sect, double zed, double pt)
    { // should match the master recalibrator
      if (sect<0 || sect>7) return -9999;

      if (pt > 1.0) pt = 1.0;

        double emcdphi_sigma_p0[8][2][4] = {0};
        double emcdphi_sigma_p1[8][2][4] = {0};
        
        emcdphi_sigma_p0[0][0][0] = 0.00141037;
        emcdphi_sigma_p0[0][0][1] = 0.00129448;
        emcdphi_sigma_p0[0][0][2] = -3.36368e-06;
        emcdphi_sigma_p0[0][0][3] = 3.83569e-06;
        emcdphi_sigma_p0[0][1][0] = 0.00178474;
        emcdphi_sigma_p0[0][1][1] = 0.000431862;
        emcdphi_sigma_p0[0][1][2] = 0.000410319;
        emcdphi_sigma_p0[0][1][3] = -5.72768e-05;
        emcdphi_sigma_p0[1][0][0] = 0.000664946;
        emcdphi_sigma_p0[1][0][1] = 0.00259923;
        emcdphi_sigma_p0[1][0][2] = -0.000580764;
        emcdphi_sigma_p0[1][0][3] = 8.62659e-05;
        emcdphi_sigma_p0[1][1][0] = 0.000574691;
        emcdphi_sigma_p0[1][1][1] = 0.00241232;
        emcdphi_sigma_p0[1][1][2] = -0.000363968;
        emcdphi_sigma_p0[1][1][3] = 4.75656e-05;
        emcdphi_sigma_p0[2][0][0] = 0.00299708;
        emcdphi_sigma_p0[2][0][1] = -0.00134271;
        emcdphi_sigma_p0[2][0][2] = 0.00109807;
        emcdphi_sigma_p0[2][0][3] = -0.000111574;
        emcdphi_sigma_p0[2][1][0] = 0.00186956;
        emcdphi_sigma_p0[2][1][1] = 0.000575597;
        emcdphi_sigma_p0[2][1][2] = 0.00020819;
        emcdphi_sigma_p0[2][1][3] = -1.442e-05;
        emcdphi_sigma_p0[3][0][0] = 0.00224121;
        emcdphi_sigma_p0[3][0][1] = -0.000826325;
        emcdphi_sigma_p0[3][0][2] = 0.00161629;
        emcdphi_sigma_p0[3][0][3] = -0.000263879;
        emcdphi_sigma_p0[3][1][0] = 0.00156908;
        emcdphi_sigma_p0[3][1][1] = 0.000813587;
        emcdphi_sigma_p0[3][1][2] = 2.76329e-05;
        emcdphi_sigma_p0[3][1][3] = 1.90514e-05;
        emcdphi_sigma_p0[4][0][0] = 0.00173436;
        emcdphi_sigma_p0[4][0][1] = 0.000154671;
        emcdphi_sigma_p0[4][0][2] = 0.000460994;
        emcdphi_sigma_p0[4][0][3] = -5.95646e-05;
        emcdphi_sigma_p0[4][1][0] = 0.00201751;
        emcdphi_sigma_p0[4][1][1] = -0.000855708;
        emcdphi_sigma_p0[4][1][2] = 0.00167168;
        emcdphi_sigma_p0[4][1][3] = -0.00027399;
        emcdphi_sigma_p0[5][0][0] = 0.00104873;
        emcdphi_sigma_p0[5][0][1] = 0.00112037;
        emcdphi_sigma_p0[5][0][2] = 2.76043e-05;
        emcdphi_sigma_p0[5][0][3] = 4.14111e-07;
        emcdphi_sigma_p0[5][1][0] = 0.000676138;
        emcdphi_sigma_p0[5][1][1] = 0.00186138;
        emcdphi_sigma_p0[5][1][2] = -0.000429;
        emcdphi_sigma_p0[5][1][3] = 8.86275e-05;
        emcdphi_sigma_p0[6][0][0] = 0.00137344;
        emcdphi_sigma_p0[6][0][1] = 0.000951017;
        emcdphi_sigma_p0[6][0][2] = 0.000134859;
        emcdphi_sigma_p0[6][0][3] = -7.22575e-06;
        emcdphi_sigma_p0[6][1][0] = 0.00123276;
        emcdphi_sigma_p0[6][1][1] = 0.00119063;
        emcdphi_sigma_p0[6][1][2] = 5.22188e-06;
        emcdphi_sigma_p0[6][1][3] = 6.30349e-06;
        emcdphi_sigma_p0[7][0][0] = 0.00127317;
        emcdphi_sigma_p0[7][0][1] = 0.00115476;
        emcdphi_sigma_p0[7][0][2] = 0.00017821;
        emcdphi_sigma_p0[7][0][3] = -3.41826e-05;
        emcdphi_sigma_p0[7][1][0] = 0.000868414;
        emcdphi_sigma_p0[7][1][1] = 0.00186304;
        emcdphi_sigma_p0[7][1][2] = -0.000267972;
        emcdphi_sigma_p0[7][1][3] = 3.69047e-05;
        emcdphi_sigma_p1[0][0][0] = -1.47728e-07;
        emcdphi_sigma_p1[0][0][1] = 3.02136e-07;
        emcdphi_sigma_p1[0][0][2] = -2.2423e-07;
        emcdphi_sigma_p1[0][0][3] = 5.67422e-08;
        emcdphi_sigma_p1[0][1][0] = -5.8907e-07;
        emcdphi_sigma_p1[0][1][1] = 1.18949e-06;
        emcdphi_sigma_p1[0][1][2] = -7.05594e-07;
        emcdphi_sigma_p1[0][1][3] = 1.35499e-07;
        emcdphi_sigma_p1[1][0][0] = -3.85954e-08;
        emcdphi_sigma_p1[1][0][1] = 1.71451e-07;
        emcdphi_sigma_p1[1][0][2] = -1.78926e-07;
        emcdphi_sigma_p1[1][0][3] = 5.19628e-08;
        emcdphi_sigma_p1[1][1][0] = -1.76641e-07;
        emcdphi_sigma_p1[1][1][1] = 4.40362e-07;
        emcdphi_sigma_p1[1][1][2] = -3.09369e-07;
        emcdphi_sigma_p1[1][1][3] = 7.11809e-08;
        emcdphi_sigma_p1[2][0][0] = -7.04165e-07;
        emcdphi_sigma_p1[2][0][1] = 1.36737e-06;
        emcdphi_sigma_p1[2][0][2] = -7.92853e-07;
        emcdphi_sigma_p1[2][0][3] = 1.44042e-07;
        emcdphi_sigma_p1[2][1][0] = -1.9788e-07;
        emcdphi_sigma_p1[2][1][1] = 4.75024e-07;
        emcdphi_sigma_p1[2][1][2] = -3.26624e-07;
        emcdphi_sigma_p1[2][1][3] = 7.58983e-08;
        emcdphi_sigma_p1[3][0][0] = -1.2624e-07;
        emcdphi_sigma_p1[3][0][1] = 3.41691e-07;
        emcdphi_sigma_p1[3][0][2] = -3.58724e-07;
        emcdphi_sigma_p1[3][0][3] = 8.3203e-08;
        emcdphi_sigma_p1[3][1][0] = -1.73065e-07;
        emcdphi_sigma_p1[3][1][1] = 3.25833e-07;
        emcdphi_sigma_p1[3][1][2] = -2.17536e-07;
        emcdphi_sigma_p1[3][1][3] = 5.45937e-08;
        emcdphi_sigma_p1[4][0][0] = -4.95462e-07;
        emcdphi_sigma_p1[4][0][1] = 9.29952e-07;
        emcdphi_sigma_p1[4][0][2] = -5.69851e-07;
        emcdphi_sigma_p1[4][0][3] = 1.16881e-07;
        emcdphi_sigma_p1[4][1][0] = -2.8018e-07;
        emcdphi_sigma_p1[4][1][1] = 6.30134e-07;
        emcdphi_sigma_p1[4][1][2] = -5.1021e-07;
        emcdphi_sigma_p1[4][1][3] = 1.06703e-07;
        emcdphi_sigma_p1[5][0][0] = -3.18829e-07;
        emcdphi_sigma_p1[5][0][1] = 6.1958e-07;
        emcdphi_sigma_p1[5][0][2] = -4.11422e-07;
        emcdphi_sigma_p1[5][0][3] = 9.30818e-08;
        emcdphi_sigma_p1[5][1][0] = -2.09769e-07;
        emcdphi_sigma_p1[5][1][1] = 4.59385e-07;
        emcdphi_sigma_p1[5][1][2] = -3.2186e-07;
        emcdphi_sigma_p1[5][1][3] = 7.74749e-08;
        emcdphi_sigma_p1[6][0][0] = -3.14754e-07;
        emcdphi_sigma_p1[6][0][1] = 6.65318e-07;
        emcdphi_sigma_p1[6][0][2] = -4.4871e-07;
        emcdphi_sigma_p1[6][0][3] = 9.75638e-08;
        emcdphi_sigma_p1[6][1][0] = -2.75568e-07;
        emcdphi_sigma_p1[6][1][1] = 6.29486e-07;
        emcdphi_sigma_p1[6][1][2] = -4.42317e-07;
        emcdphi_sigma_p1[6][1][3] = 1.00008e-07;
        emcdphi_sigma_p1[7][0][0] = -1.34266e-07;
        emcdphi_sigma_p1[7][0][1] = 3.58167e-07;
        emcdphi_sigma_p1[7][0][2] = -3.10253e-07;
        emcdphi_sigma_p1[7][0][3] = 7.80005e-08;
        emcdphi_sigma_p1[7][1][0] = -2.55186e-07;
        emcdphi_sigma_p1[7][1][1] = 6.23309e-07;
        emcdphi_sigma_p1[7][1][2] = -4.37776e-07;
        emcdphi_sigma_p1[7][1][3] = 9.83415e-08;

        int ichargebin = 0;
        if (charge==1) ichargebin = 1;
        double p0 = emcdphi_sigma_p0[sect][ichargebin][0]+emcdphi_sigma_p0[sect][ichargebin][1]/pt+emcdphi_sigma_p0[sect][ichargebin][2]/(pt*pt)+emcdphi_sigma_p0[sect][ichargebin][3]/(pt*pt*pt);
        double p1 = emcdphi_sigma_p1[sect][ichargebin][0]+emcdphi_sigma_p1[sect][ichargebin][1]/pt+emcdphi_sigma_p1[sect][ichargebin][2]/(pt*pt)+emcdphi_sigma_p1[sect][ichargebin][3]/(pt*pt*pt);

        return p0+p1*zed*zed;
    }

    double Run15Cut_noVTX::get_emcdz_mean_data(int charge, int sect, double theta, double pt)
    { // should match the master recalibrator
        if (sect<0 || sect>7) return -9999;

        if (pt > 1.0) pt = 1.0;

        double emcdz_mean_p0[8][2][4] = {0};
        double emcdz_mean_p1[8][2][4] = {0};
        double emcdz_mean_p2[8][2][4] = {0};

        emcdz_mean_p0[0][0][0] = 2.07749;
        emcdz_mean_p0[0][0][1] = -0.0667507;
        emcdz_mean_p0[0][0][2] = 0.0106319;
        emcdz_mean_p0[0][0][3] = -0.00388457;
        emcdz_mean_p0[0][1][0] = 2.11328;
        emcdz_mean_p0[0][1][1] = 0.0036691;
        emcdz_mean_p0[0][1][2] = 0.00811758;
        emcdz_mean_p0[0][1][3] = -0.00412672;
        emcdz_mean_p0[1][0][0] = 2.11684;
        emcdz_mean_p0[1][0][1] = -0.0239699;
        emcdz_mean_p0[1][0][2] = -0.00118696;
        emcdz_mean_p0[1][0][3] = -0.00285449;
        emcdz_mean_p0[1][1][0] = 2.1566;
        emcdz_mean_p0[1][1][1] = -0.0578822;
        emcdz_mean_p0[1][1][2] = 0.0273808;
        emcdz_mean_p0[1][1][3] = -0.00475005;
        emcdz_mean_p0[2][0][0] = 2.06503;
        emcdz_mean_p0[2][0][1] = -0.0855544;
        emcdz_mean_p0[2][0][2] = 0.0695773;
        emcdz_mean_p0[2][0][3] = -0.0140118;
        emcdz_mean_p0[2][1][0] = 1.99001;
        emcdz_mean_p0[2][1][1] = -0.0474925;
        emcdz_mean_p0[2][1][2] = 0.00856221;
        emcdz_mean_p0[2][1][3] = -0.00118028;
        emcdz_mean_p0[3][0][0] = 2.33071;
        emcdz_mean_p0[3][0][1] = 0.232417;
        emcdz_mean_p0[3][0][2] = -0.109876;
        emcdz_mean_p0[3][0][3] = 0.0129316;
        emcdz_mean_p0[3][1][0] = 2.27819;
        emcdz_mean_p0[3][1][1] = -0.0560718;
        emcdz_mean_p0[3][1][2] = -0.00942632;
        emcdz_mean_p0[3][1][3] = -0.00192469;
        emcdz_mean_p0[4][0][0] = -0.33688;
        emcdz_mean_p0[4][0][1] = 0.649543;
        emcdz_mean_p0[4][0][2] = -0.209523;
        emcdz_mean_p0[4][0][3] = 0.0183074;
        emcdz_mean_p0[4][1][0] = -0.0842654;
        emcdz_mean_p0[4][1][1] = -0.157645;
        emcdz_mean_p0[4][1][2] = 0.0271038;
        emcdz_mean_p0[4][1][3] = -0.00560851;
        emcdz_mean_p0[5][0][0] = -0.502164;
        emcdz_mean_p0[5][0][1] = 0.125478;
        emcdz_mean_p0[5][0][2] = -0.0333523;
        emcdz_mean_p0[5][0][3] = 0.00159093;
        emcdz_mean_p0[5][1][0] = -0.402118;
        emcdz_mean_p0[5][1][1] = -0.11731;
        emcdz_mean_p0[5][1][2] = 0.0118945;
        emcdz_mean_p0[5][1][3] = -0.0023277;
        emcdz_mean_p0[6][0][0] = -0.230521;
        emcdz_mean_p0[6][0][1] = 0.00403165;
        emcdz_mean_p0[6][0][2] = -0.0291689;
        emcdz_mean_p0[6][0][3] = 0.00233649;
        emcdz_mean_p0[6][1][0] = -0.225675;
        emcdz_mean_p0[6][1][1] = 0.0445658;
        emcdz_mean_p0[6][1][2] = -0.0711755;
        emcdz_mean_p0[6][1][3] = 0.00724544;
        emcdz_mean_p0[7][0][0] = -0.889693;
        emcdz_mean_p0[7][0][1] = -0.0772476;
        emcdz_mean_p0[7][0][2] = -0.0198825;
        emcdz_mean_p0[7][0][3] = 0.00510008;
        emcdz_mean_p0[7][1][0] = -0.856172;
        emcdz_mean_p0[7][1][1] = 0.0283176;
        emcdz_mean_p0[7][1][2] = 0.0159156;
        emcdz_mean_p0[7][1][3] = -0.00687518;
        emcdz_mean_p1[0][0][0] = -0.628392;
        emcdz_mean_p1[0][0][1] = 0.268343;
        emcdz_mean_p1[0][0][2] = 0.60505;
        emcdz_mean_p1[0][0][3] = -0.11881;
        emcdz_mean_p1[0][1][0] = 0.334958;
        emcdz_mean_p1[0][1][1] = -0.499551;
        emcdz_mean_p1[0][1][2] = 1.50597;
        emcdz_mean_p1[0][1][3] = -0.240155;
        emcdz_mean_p1[1][0][0] = 0.446609;
        emcdz_mean_p1[1][0][1] = -1.18293;
        emcdz_mean_p1[1][0][2] = 1.07037;
        emcdz_mean_p1[1][0][3] = -0.169707;
        emcdz_mean_p1[1][1][0] = -0.255764;
        emcdz_mean_p1[1][1][1] = 0.779847;
        emcdz_mean_p1[1][1][2] = 0.567595;
        emcdz_mean_p1[1][1][3] = -0.105314;
        emcdz_mean_p1[2][0][0] = -1.05879;
        emcdz_mean_p1[2][0][1] = -0.701269;
        emcdz_mean_p1[2][0][2] = 0.765676;
        emcdz_mean_p1[2][0][3] = -0.0841352;
        emcdz_mean_p1[2][1][0] = -0.857137;
        emcdz_mean_p1[2][1][1] = -0.385358;
        emcdz_mean_p1[2][1][2] = 1.25223;
        emcdz_mean_p1[2][1][3] = -0.210071;
        emcdz_mean_p1[3][0][0] = -3.86975;
        emcdz_mean_p1[3][0][1] = 1.64601;
        emcdz_mean_p1[3][0][2] = 0.440527;
        emcdz_mean_p1[3][0][3] = -0.109959;
        emcdz_mean_p1[3][1][0] = -1.32342;
        emcdz_mean_p1[3][1][1] = -1.17826;
        emcdz_mean_p1[3][1][2] = 1.38904;
        emcdz_mean_p1[3][1][3] = -0.207124;
        emcdz_mean_p1[4][0][0] = -1.5508;
        emcdz_mean_p1[4][0][1] = -2.06738;
        emcdz_mean_p1[4][0][2] = 2.28478;
        emcdz_mean_p1[4][0][3] = -0.379651;
        emcdz_mean_p1[4][1][0] = -2.58486;
        emcdz_mean_p1[4][1][1] = -1.95865;
        emcdz_mean_p1[4][1][2] = 2.57619;
        emcdz_mean_p1[4][1][3] = -0.426734;
        emcdz_mean_p1[5][0][0] = -1.24747;
        emcdz_mean_p1[5][0][1] = -0.864759;
        emcdz_mean_p1[5][0][2] = 1.58153;
        emcdz_mean_p1[5][0][3] = -0.259566;
        emcdz_mean_p1[5][1][0] = -1.57807;
        emcdz_mean_p1[5][1][1] = -1.05401;
        emcdz_mean_p1[5][1][2] = 1.16475;
        emcdz_mean_p1[5][1][3] = -0.158246;
        emcdz_mean_p1[6][0][0] = 3.08687;
        emcdz_mean_p1[6][0][1] = 1.5191;
        emcdz_mean_p1[6][0][2] = 0.861191;
        emcdz_mean_p1[6][0][3] = -0.131822;
        emcdz_mean_p1[6][1][0] = 3.21063;
        emcdz_mean_p1[6][1][1] = -0.044293;
        emcdz_mean_p1[6][1][2] = 1.42082;
        emcdz_mean_p1[6][1][3] = -0.240425;
        emcdz_mean_p1[7][0][0] = 0.725055;
        emcdz_mean_p1[7][0][1] = 3.84712;
        emcdz_mean_p1[7][0][2] = -0.127493;
        emcdz_mean_p1[7][0][3] = 0.015227;
        emcdz_mean_p1[7][1][0] = 2.08493;
        emcdz_mean_p1[7][1][1] = 0.344412;
        emcdz_mean_p1[7][1][2] = 1.05915;
        emcdz_mean_p1[7][1][3] = -0.177228;
        emcdz_mean_p2[0][0][0] = -0.166409;
        emcdz_mean_p2[0][0][1] = 13.4156;
        emcdz_mean_p2[0][0][2] = -6.81109;
        emcdz_mean_p2[0][0][3] = 0.198939;
        emcdz_mean_p2[0][1][0] = -4.49824;
        emcdz_mean_p2[0][1][1] = 19.0422;
        emcdz_mean_p2[0][1][2] = -11.5818;
        emcdz_mean_p2[0][1][3] = 1.15807;
        emcdz_mean_p2[1][0][0] = -5.55632;
        emcdz_mean_p2[1][0][1] = 29.6413;
        emcdz_mean_p2[1][0][2] = -12.9332;
        emcdz_mean_p2[1][0][3] = 0.813299;
        emcdz_mean_p2[1][1][0] = 1.58935;
        emcdz_mean_p2[1][1][1] = 18.374;
        emcdz_mean_p2[1][1][2] = -9.58849;
        emcdz_mean_p2[1][1][3] = 0.536702;
        emcdz_mean_p2[2][0][0] = 0.676144;
        emcdz_mean_p2[2][0][1] = 19.9519;
        emcdz_mean_p2[2][0][2] = -10.4516;
        emcdz_mean_p2[2][0][3] = 0.548094;
        emcdz_mean_p2[2][1][0] = -20.9481;
        emcdz_mean_p2[2][1][1] = 52.8226;
        emcdz_mean_p2[2][1][2] = -25.4153;
        emcdz_mean_p2[2][1][3] = 2.73264;
        emcdz_mean_p2[3][0][0] = 3.30125;
        emcdz_mean_p2[3][0][1] = 4.42775;
        emcdz_mean_p2[3][0][2] = 1.50295;
        emcdz_mean_p2[3][0][3] = -1.3319;
        emcdz_mean_p2[3][1][0] = -13.7402;
        emcdz_mean_p2[3][1][1] = 37.2414;
        emcdz_mean_p2[3][1][2] = -16.1031;
        emcdz_mean_p2[3][1][3] = 1.30578;
        emcdz_mean_p2[4][0][0] = -15.5741;
        emcdz_mean_p2[4][0][1] = 44.3712;
        emcdz_mean_p2[4][0][2] = -22.3787;
        emcdz_mean_p2[4][0][3] = 2.48858;
        emcdz_mean_p2[4][1][0] = -12.173;
        emcdz_mean_p2[4][1][1] = 45.763;
        emcdz_mean_p2[4][1][2] = -24.3997;
        emcdz_mean_p2[4][1][3] = 2.89083;
        emcdz_mean_p2[5][0][0] = -15.307;
        emcdz_mean_p2[5][0][1] = 40.8074;
        emcdz_mean_p2[5][0][2] = -19.4084;
        emcdz_mean_p2[5][0][3] = 2.01019;
        emcdz_mean_p2[5][1][0] = -16.5034;
        emcdz_mean_p2[5][1][1] = 42.8703;
        emcdz_mean_p2[5][1][2] = -20.4826;
        emcdz_mean_p2[5][1][3] = 2.08145;
        emcdz_mean_p2[6][0][0] = -1.43309;
        emcdz_mean_p2[6][0][1] = 20.5137;
        emcdz_mean_p2[6][0][2] = -11.9926;
        emcdz_mean_p2[6][0][3] = 1.05398;
        emcdz_mean_p2[6][1][0] = -0.331068;
        emcdz_mean_p2[6][1][1] = 23.0057;
        emcdz_mean_p2[6][1][2] = -13.9274;
        emcdz_mean_p2[6][1][3] = 1.36268;
        emcdz_mean_p2[7][0][0] = 11.2281;
        emcdz_mean_p2[7][0][1] = -5.05409;
        emcdz_mean_p2[7][0][2] = 0.172955;
        emcdz_mean_p2[7][0][3] = -0.418589;
        emcdz_mean_p2[7][1][0] = 3.50587;
        emcdz_mean_p2[7][1][1] = 9.50003;
        emcdz_mean_p2[7][1][2] = -4.10346;
        emcdz_mean_p2[7][1][3] = -0.19347;


        int ichargebin = 0;
        if (charge==1) ichargebin = 1;
        double p0 = emcdz_mean_p0[sect][ichargebin][0]+emcdz_mean_p0[sect][ichargebin][1]/pt+emcdz_mean_p0[sect][ichargebin][2]/(pt*pt)+emcdz_mean_p0[sect][ichargebin][3]/(pt*pt*pt);
        double p1 = emcdz_mean_p1[sect][ichargebin][0]+emcdz_mean_p1[sect][ichargebin][1]/pt+emcdz_mean_p1[sect][ichargebin][2]/(pt*pt)+emcdz_mean_p1[sect][ichargebin][3]/(pt*pt*pt);
        double p2 = emcdz_mean_p2[sect][ichargebin][0]+emcdz_mean_p2[sect][ichargebin][1]/pt+emcdz_mean_p2[sect][ichargebin][2]/(pt*pt)+emcdz_mean_p2[sect][ichargebin][3]/(pt*pt*pt);

        return p0+p1*(theta-TMath::Pi()/2)+p2*(theta-TMath::Pi()/2)*(theta-TMath::Pi()/2)*(theta-TMath::Pi()/2);
    }

    double Run15Cut_noVTX::get_emcdz_sigma_data(int charge, int sect, double theta, double pt)
    { // should match the master recalibrator
        if (sect<0 || sect>7) return -9999;

        if (pt > 1.0) pt = 1.0;

        double emcdz_sigma_p0[8][2][4] = {0};
        double emcdz_sigma_p1[8][2][4] = {0};
        double emcdz_sigma_p2[8][2][4] = {0};

        emcdz_sigma_p0[0][0][0] = 1.40424;
        emcdz_sigma_p0[0][0][1] = 0.532701;
        emcdz_sigma_p0[0][0][2] = 0.0269623;
        emcdz_sigma_p0[0][0][3] = 0.000810838;
        emcdz_sigma_p0[0][1][0] = 1.36042;
        emcdz_sigma_p0[0][1][1] = 0.660237;
        emcdz_sigma_p0[0][1][2] = -0.028261;
        emcdz_sigma_p0[0][1][3] = 0.00975256;
        emcdz_sigma_p0[1][0][0] = 0.990142;
        emcdz_sigma_p0[1][0][1] = 1.32969;
        emcdz_sigma_p0[1][0][2] = -0.279067;
        emcdz_sigma_p0[1][0][3] = 0.0396715;
        emcdz_sigma_p0[1][1][0] = 1.19638;
        emcdz_sigma_p0[1][1][1] = 0.9124;
        emcdz_sigma_p0[1][1][2] = -0.0686257;
        emcdz_sigma_p0[1][1][3] = 0.0116749;
        emcdz_sigma_p0[2][0][0] = 1.4226;
        emcdz_sigma_p0[2][0][1] = 0.641658;
        emcdz_sigma_p0[2][0][2] = -0.0328482;
        emcdz_sigma_p0[2][0][3] = 0.0203068;
        emcdz_sigma_p0[2][1][0] = 1.23707;
        emcdz_sigma_p0[2][1][1] = 0.910779;
        emcdz_sigma_p0[2][1][2] = -0.0937644;
        emcdz_sigma_p0[2][1][3] = 0.0114064;
        emcdz_sigma_p0[3][0][0] = 1.41091;
        emcdz_sigma_p0[3][0][1] = 0.28968;
        emcdz_sigma_p0[3][0][2] = 0.480786;
        emcdz_sigma_p0[3][0][3] = -0.0870199;
        emcdz_sigma_p0[3][1][0] = 1.22671;
        emcdz_sigma_p0[3][1][1] = 0.845114;
        emcdz_sigma_p0[3][1][2] = -0.120977;
        emcdz_sigma_p0[3][1][3] = 0.0208518;
        emcdz_sigma_p0[4][0][0] = 1.43176;
        emcdz_sigma_p0[4][0][1] = 0.539892;
        emcdz_sigma_p0[4][0][2] = 0.00868273;
        emcdz_sigma_p0[4][0][3] = 0.002705;
        emcdz_sigma_p0[4][1][0] = 1.65506;
        emcdz_sigma_p0[4][1][1] = -0.0356055;
        emcdz_sigma_p0[4][1][2] = 0.577499;
        emcdz_sigma_p0[4][1][3] = -0.0942642;
        emcdz_sigma_p0[5][0][0] = 1.22435;
        emcdz_sigma_p0[5][0][1] = 0.78406;
        emcdz_sigma_p0[5][0][2] = -0.0799825;
        emcdz_sigma_p0[5][0][3] = 0.012424;
        emcdz_sigma_p0[5][1][0] = 1.18693;
        emcdz_sigma_p0[5][1][1] = 0.917388;
        emcdz_sigma_p0[5][1][2] = -0.193623;
        emcdz_sigma_p0[5][1][3] = 0.0396455;
        emcdz_sigma_p0[6][0][0] = 1.22429;
        emcdz_sigma_p0[6][0][1] = 0.986458;
        emcdz_sigma_p0[6][0][2] = -0.106151;
        emcdz_sigma_p0[6][0][3] = 0.0166868;
        emcdz_sigma_p0[6][1][0] = 1.39509;
        emcdz_sigma_p0[6][1][1] = 0.728259;
        emcdz_sigma_p0[6][1][2] = -0.00515467;
        emcdz_sigma_p0[6][1][3] = 0.00269852;
        emcdz_sigma_p0[7][0][0] = 1.34954;
        emcdz_sigma_p0[7][0][1] = 0.806469;
        emcdz_sigma_p0[7][0][2] = -0.0236622;
        emcdz_sigma_p0[7][0][3] = 0.00614129;
        emcdz_sigma_p0[7][1][0] = 1.28746;
        emcdz_sigma_p0[7][1][1] = 0.956151;
        emcdz_sigma_p0[7][1][2] = -0.115246;
        emcdz_sigma_p0[7][1][3] = 0.0175181;
        emcdz_sigma_p1[0][0][0] = -0.0114234;
        emcdz_sigma_p1[0][0][1] = -0.129531;
        emcdz_sigma_p1[0][0][2] = 0.0948669;
        emcdz_sigma_p1[0][0][3] = -0.0155885;
        emcdz_sigma_p1[0][1][0] = 0.00301762;
        emcdz_sigma_p1[0][1][1] = 0.0690506;
        emcdz_sigma_p1[0][1][2] = -0.0320489;
        emcdz_sigma_p1[0][1][3] = 0.000857986;
        emcdz_sigma_p1[1][0][0] = 0.358859;
        emcdz_sigma_p1[1][0][1] = -0.673739;
        emcdz_sigma_p1[1][0][2] = 0.278322;
        emcdz_sigma_p1[1][0][3] = -0.032644;
        emcdz_sigma_p1[1][1][0] = -0.212916;
        emcdz_sigma_p1[1][1][1] = 0.338926;
        emcdz_sigma_p1[1][1][2] = -0.154653;
        emcdz_sigma_p1[1][1][3] = 0.0200491;
        emcdz_sigma_p1[2][0][0] = 0.66915;
        emcdz_sigma_p1[2][0][1] = -0.993077;
        emcdz_sigma_p1[2][0][2] = 0.438036;
        emcdz_sigma_p1[2][0][3] = -0.0560642;
        emcdz_sigma_p1[2][1][0] = 0.275057;
        emcdz_sigma_p1[2][1][1] = -0.273699;
        emcdz_sigma_p1[2][1][2] = 0.0730386;
        emcdz_sigma_p1[2][1][3] = -0.00530808;
        emcdz_sigma_p1[3][0][0] = 0.124933;
        emcdz_sigma_p1[3][0][1] = -0.0837411;
        emcdz_sigma_p1[3][0][2] = -0.0443678;
        emcdz_sigma_p1[3][0][3] = 0.0142981;
        emcdz_sigma_p1[3][1][0] = 0.252185;
        emcdz_sigma_p1[3][1][1] = -0.259185;
        emcdz_sigma_p1[3][1][2] = 0.0711987;
        emcdz_sigma_p1[3][1][3] = -0.00710309;
        emcdz_sigma_p1[4][0][0] = 0.166964;
        emcdz_sigma_p1[4][0][1] = -0.1277;
        emcdz_sigma_p1[4][0][2] = -0.026295;
        emcdz_sigma_p1[4][0][3] = 0.0117096;
        emcdz_sigma_p1[4][1][0] = 1.60537;
        emcdz_sigma_p1[4][1][1] = -3.31847;
        emcdz_sigma_p1[4][1][2] = 1.79482;
        emcdz_sigma_p1[4][1][3] = -0.248747;
        emcdz_sigma_p1[5][0][0] = -0.0849513;
        emcdz_sigma_p1[5][0][1] = 0.0268748;
        emcdz_sigma_p1[5][0][2] = 0.0241766;
        emcdz_sigma_p1[5][0][3] = -0.00561768;
        emcdz_sigma_p1[5][1][0] = 0.317887;
        emcdz_sigma_p1[5][1][1] = -0.529958;
        emcdz_sigma_p1[5][1][2] = 0.246963;
        emcdz_sigma_p1[5][1][3] = -0.02886;
        emcdz_sigma_p1[6][0][0] = 0.306289;
        emcdz_sigma_p1[6][0][1] = -0.444749;
        emcdz_sigma_p1[6][0][2] = 0.220823;
        emcdz_sigma_p1[6][0][3] = -0.0301276;
        emcdz_sigma_p1[6][1][0] = -0.203964;
        emcdz_sigma_p1[6][1][1] = 0.278055;
        emcdz_sigma_p1[6][1][2] = -0.0837538;
        emcdz_sigma_p1[6][1][3] = 0.00770246;
        emcdz_sigma_p1[7][0][0] = -0.110395;
        emcdz_sigma_p1[7][0][1] = 0.411956;
        emcdz_sigma_p1[7][0][2] = -0.212244;
        emcdz_sigma_p1[7][0][3] = 0.0333358;
        emcdz_sigma_p1[7][1][0] = 0.198124;
        emcdz_sigma_p1[7][1][1] = 0.0299898;
        emcdz_sigma_p1[7][1][2] = -0.0782488;
        emcdz_sigma_p1[7][1][3] = 0.0151031;
        emcdz_sigma_p2[0][0][0] = 3.29336;
        emcdz_sigma_p2[0][0][1] = -3.89797;
        emcdz_sigma_p2[0][0][2] = 1.78872;
        emcdz_sigma_p2[0][0][3] = -0.16915;
        emcdz_sigma_p2[0][1][0] = 4.00098;
        emcdz_sigma_p2[0][1][1] = -5.06604;
        emcdz_sigma_p2[0][1][2] = 2.07786;
        emcdz_sigma_p2[0][1][3] = -0.137955;
        emcdz_sigma_p2[1][0][0] = 4.092;
        emcdz_sigma_p2[1][0][1] = -4.58612;
        emcdz_sigma_p2[1][0][2] = 2.01116;
        emcdz_sigma_p2[1][0][3] = -0.21395;
        emcdz_sigma_p2[1][1][0] = 3.72275;
        emcdz_sigma_p2[1][1][1] = -3.35835;
        emcdz_sigma_p2[1][1][2] = 1.34504;
        emcdz_sigma_p2[1][1][3] = -0.111216;
        emcdz_sigma_p2[2][0][0] = 0.71945;
        emcdz_sigma_p2[2][0][1] = 0.913752;
        emcdz_sigma_p2[2][0][2] = -1.00441;
        emcdz_sigma_p2[2][0][3] = 0.305539;
        emcdz_sigma_p2[2][1][0] = 3.70427;
        emcdz_sigma_p2[2][1][1] = -4.18196;
        emcdz_sigma_p2[2][1][2] = 1.77506;
        emcdz_sigma_p2[2][1][3] = -0.163448;
        emcdz_sigma_p2[3][0][0] = 3.91264;
        emcdz_sigma_p2[3][0][1] = -6.31651;
        emcdz_sigma_p2[3][0][2] = 4.02327;
        emcdz_sigma_p2[3][0][3] = -0.551946;
        emcdz_sigma_p2[3][1][0] = 3.07119;
        emcdz_sigma_p2[3][1][1] = -2.74912;
        emcdz_sigma_p2[3][1][2] = 1.01263;
        emcdz_sigma_p2[3][1][3] = -0.0613612;
        emcdz_sigma_p2[4][0][0] = 3.09458;
        emcdz_sigma_p2[4][0][1] = -3.58545;
        emcdz_sigma_p2[4][0][2] = 1.7685;
        emcdz_sigma_p2[4][0][3] = -0.179403;
        emcdz_sigma_p2[4][1][0] = 0.79294;
        emcdz_sigma_p2[4][1][1] = -1.73736;
        emcdz_sigma_p2[4][1][2] = 2.34689;
        emcdz_sigma_p2[4][1][3] = -0.376214;
        emcdz_sigma_p2[5][0][0] = 2.6282;
        emcdz_sigma_p2[5][0][1] = -2.59349;
        emcdz_sigma_p2[5][0][2] = 1.07194;
        emcdz_sigma_p2[5][0][3] = -0.059606;
        emcdz_sigma_p2[5][1][0] = -0.0646339;
        emcdz_sigma_p2[5][1][1] = 1.97692;
        emcdz_sigma_p2[5][1][2] = -1.38003;
        emcdz_sigma_p2[5][1][3] = 0.367566;
        emcdz_sigma_p2[6][0][0] = 5.79806;
        emcdz_sigma_p2[6][0][1] = -5.46632;
        emcdz_sigma_p2[6][0][2] = 1.91623;
        emcdz_sigma_p2[6][0][3] = -0.126355;
        emcdz_sigma_p2[6][1][0] = 3.26253;
        emcdz_sigma_p2[6][1][1] = -2.35803;
        emcdz_sigma_p2[6][1][2] = 1.04011;
        emcdz_sigma_p2[6][1][3] = -0.0658025;
        emcdz_sigma_p2[7][0][0] = 1.69454;
        emcdz_sigma_p2[7][0][1] = 0.714912;
        emcdz_sigma_p2[7][0][2] = -0.975239;
        emcdz_sigma_p2[7][0][3] = 0.292297;
        emcdz_sigma_p2[7][1][0] = 7.42308;
        emcdz_sigma_p2[7][1][1] = -9.30516;
        emcdz_sigma_p2[7][1][2] = 4.02089;
        emcdz_sigma_p2[7][1][3] = -0.461077;


        int ichargebin = 0;
        if (charge==1) ichargebin = 1;
        double p0 = emcdz_sigma_p0[sect][ichargebin][0]+emcdz_sigma_p0[sect][ichargebin][1]/pt+emcdz_sigma_p0[sect][ichargebin][2]/(pt*pt)+emcdz_sigma_p0[sect][ichargebin][3]/(pt*pt*pt);
        double p1 = emcdz_sigma_p1[sect][ichargebin][0]+emcdz_sigma_p1[sect][ichargebin][1]/pt+emcdz_sigma_p1[sect][ichargebin][2]/(pt*pt)+emcdz_sigma_p1[sect][ichargebin][3]/(pt*pt*pt);
        double p2 = emcdz_sigma_p2[sect][ichargebin][0]+emcdz_sigma_p2[sect][ichargebin][1]/pt+emcdz_sigma_p2[sect][ichargebin][2]/(pt*pt)+emcdz_sigma_p2[sect][ichargebin][3]/(pt*pt*pt);

        return p0+p1*(theta-TMath::Pi()/2)+p2*(theta-TMath::Pi()/2)*(theta-TMath::Pi()/2);
    }
    
    double Run15Cut_noVTX::get_emcdphi_mean_sim(int charge, int sect, double zed, double pt)
    { // should match the master recalibrator
      if (sect<0 || sect>7) return -9999;

      if (pt > 1.0) pt = 1.0;

        double emcdphi_mean_p0[8][2][4] = {0};
        double emcdphi_mean_p1[8][2][4] = {0};
        double emcdphi_mean_p2[8][2][4] = {0};

        emcdphi_mean_p0[0][0][0] = -0.0102245;
        emcdphi_mean_p0[0][0][1] = -0.00123886;
        emcdphi_mean_p0[0][0][2] = -0.000265934;
        emcdphi_mean_p0[0][0][3] = 5.59825e-05;
        emcdphi_mean_p0[0][1][0] = -0.00907688;
        emcdphi_mean_p0[0][1][1] = 0.00238607;
        emcdphi_mean_p0[0][1][2] = -0.000883117;
        emcdphi_mean_p0[0][1][3] = 0.00017809;
        emcdphi_mean_p0[1][0][0] = -0.00570324;
        emcdphi_mean_p0[1][0][1] = -0.000900595;
        emcdphi_mean_p0[1][0][2] = -0.000572563;
        emcdphi_mean_p0[1][0][3] = 0.000113364;
        emcdphi_mean_p0[1][1][0] = -0.00476767;
        emcdphi_mean_p0[1][1][1] = 0.0010628;
        emcdphi_mean_p0[1][1][2] = 0.000366078;
        emcdphi_mean_p0[1][1][3] = -6.16097e-05;
        emcdphi_mean_p0[2][0][0] = -0.00375697;
        emcdphi_mean_p0[2][0][1] = -0.00209447;
        emcdphi_mean_p0[2][0][2] = 0.000176419;
        emcdphi_mean_p0[2][0][3] = -1.6633e-05;
        emcdphi_mean_p0[2][1][0] = -0.00242908;
        emcdphi_mean_p0[2][1][1] = 0.000316767;
        emcdphi_mean_p0[2][1][2] = 0.000458921;
        emcdphi_mean_p0[2][1][3] = -4.43834e-05;
        emcdphi_mean_p0[3][0][0] = -0.00427007;
        emcdphi_mean_p0[3][0][1] = -0.000986081;
        emcdphi_mean_p0[3][0][2] = 0.000168258;
        emcdphi_mean_p0[3][0][3] = -8.96049e-05;
        emcdphi_mean_p0[3][1][0] = -0.0015831;
        emcdphi_mean_p0[3][1][1] = 0.000164289;
        emcdphi_mean_p0[3][1][2] = 0.000664478;
        emcdphi_mean_p0[3][1][3] = -8.81733e-05;
        emcdphi_mean_p0[4][0][0] = 0.00234347;
        emcdphi_mean_p0[4][0][1] = -0.00340587;
        emcdphi_mean_p0[4][0][2] = 0.00100951;
        emcdphi_mean_p0[4][0][3] = -0.00015424;
        emcdphi_mean_p0[4][1][0] = 0.00383835;
        emcdphi_mean_p0[4][1][1] = -0.000400153;
        emcdphi_mean_p0[4][1][2] = 0.000684577;
        emcdphi_mean_p0[4][1][3] = -5.76856e-05;
        emcdphi_mean_p0[5][0][0] = 0.00440802;
        emcdphi_mean_p0[5][0][1] = -0.000500352;
        emcdphi_mean_p0[5][0][2] = -0.000458861;
        emcdphi_mean_p0[5][0][3] = 5.63092e-05;
        emcdphi_mean_p0[5][1][0] = 0.00599295;
        emcdphi_mean_p0[5][1][1] = 0.0012609;
        emcdphi_mean_p0[5][1][2] = 0.000317049;
        emcdphi_mean_p0[5][1][3] = -8.06731e-05;
        emcdphi_mean_p0[6][0][0] = -0.00201867;
        emcdphi_mean_p0[6][0][1] = -0.00220893;
        emcdphi_mean_p0[6][0][2] = -0.000873702;
        emcdphi_mean_p0[6][0][3] = 0.000122708;
        emcdphi_mean_p0[6][1][0] = -0.00240969;
        emcdphi_mean_p0[6][1][1] = 0.00838513;
        emcdphi_mean_p0[6][1][2] = -0.00169045;
        emcdphi_mean_p0[6][1][3] = 0.000232288;
        emcdphi_mean_p0[7][0][0] = 0.000275736;
        emcdphi_mean_p0[7][0][1] = -0.00589551;
        emcdphi_mean_p0[7][0][2] = 0.00104682;
        emcdphi_mean_p0[7][0][3] = -0.000166673;
        emcdphi_mean_p0[7][1][0] = 0.00101324;
        emcdphi_mean_p0[7][1][1] = 0.0038447;
        emcdphi_mean_p0[7][1][2] = 0.000278744;
        emcdphi_mean_p0[7][1][3] = -4.67713e-05;
        emcdphi_mean_p1[0][0][0] = 1.51875e-06;
        emcdphi_mean_p1[0][0][1] = -1.09992e-05;
        emcdphi_mean_p1[0][0][2] = 8.70743e-06;
        emcdphi_mean_p1[0][0][3] = -1.54151e-06;
        emcdphi_mean_p1[0][1][0] = 1.68799e-05;
        emcdphi_mean_p1[0][1][1] = -2.93149e-05;
        emcdphi_mean_p1[0][1][2] = 1.45935e-05;
        emcdphi_mean_p1[0][1][3] = -2.32956e-06;
        emcdphi_mean_p1[1][0][0] = 7.95399e-06;
        emcdphi_mean_p1[1][0][1] = -1.43484e-05;
        emcdphi_mean_p1[1][0][2] = 7.69883e-06;
        emcdphi_mean_p1[1][0][3] = -1.26134e-06;
        emcdphi_mean_p1[1][1][0] = -3.6499e-05;
        emcdphi_mean_p1[1][1][1] = 5.57482e-05;
        emcdphi_mean_p1[1][1][2] = -2.42738e-05;
        emcdphi_mean_p1[1][1][3] = 3.10958e-06;
        emcdphi_mean_p1[2][0][0] = -1.03663e-05;
        emcdphi_mean_p1[2][0][1] = 1.28988e-05;
        emcdphi_mean_p1[2][0][2] = -4.71365e-06;
        emcdphi_mean_p1[2][0][3] = 5.78652e-07;
        emcdphi_mean_p1[2][1][0] = -8.68341e-07;
        emcdphi_mean_p1[2][1][1] = -5.21584e-06;
        emcdphi_mean_p1[2][1][2] = 3.68142e-06;
        emcdphi_mean_p1[2][1][3] = -5.54002e-07;
        emcdphi_mean_p1[3][0][0] = -1.16695e-05;
        emcdphi_mean_p1[3][0][1] = 2.06628e-05;
        emcdphi_mean_p1[3][0][2] = -1.12964e-05;
        emcdphi_mean_p1[3][0][3] = 2.00801e-06;
        emcdphi_mean_p1[3][1][0] = -1.61863e-05;
        emcdphi_mean_p1[3][1][1] = 2.39648e-05;
        emcdphi_mean_p1[3][1][2] = -1.05488e-05;
        emcdphi_mean_p1[3][1][3] = 1.33619e-06;
        emcdphi_mean_p1[4][0][0] = -6.29792e-06;
        emcdphi_mean_p1[4][0][1] = 1.02809e-05;
        emcdphi_mean_p1[4][0][2] = -3.79567e-06;
        emcdphi_mean_p1[4][0][3] = 4.2012e-07;
        emcdphi_mean_p1[4][1][0] = -4.40508e-05;
        emcdphi_mean_p1[4][1][1] = 7.43056e-05;
        emcdphi_mean_p1[4][1][2] = -3.64042e-05;
        emcdphi_mean_p1[4][1][3] = 5.19427e-06;
        emcdphi_mean_p1[5][0][0] = 1.71482e-05;
        emcdphi_mean_p1[5][0][1] = -2.81932e-05;
        emcdphi_mean_p1[5][0][2] = 1.42706e-05;
        emcdphi_mean_p1[5][0][3] = -2.08485e-06;
        emcdphi_mean_p1[5][1][0] = -5.88652e-06;
        emcdphi_mean_p1[5][1][1] = 5.42148e-06;
        emcdphi_mean_p1[5][1][2] = -2.18887e-06;
        emcdphi_mean_p1[5][1][3] = 2.43981e-07;
        emcdphi_mean_p1[6][0][0] = 1.09948e-05;
        emcdphi_mean_p1[6][0][1] = -1.65281e-05;
        emcdphi_mean_p1[6][0][2] = 7.87901e-06;
        emcdphi_mean_p1[6][0][3] = -1.09749e-06;
        emcdphi_mean_p1[6][1][0] = 1.45292e-05;
        emcdphi_mean_p1[6][1][1] = -2.55144e-05;
        emcdphi_mean_p1[6][1][2] = 1.15795e-05;
        emcdphi_mean_p1[6][1][3] = -1.6401e-06;
        emcdphi_mean_p1[7][0][0] = 1.74894e-05;
        emcdphi_mean_p1[7][0][1] = -2.8022e-05;
        emcdphi_mean_p1[7][0][2] = 1.31916e-05;
        emcdphi_mean_p1[7][0][3] = -1.74824e-06;
        emcdphi_mean_p1[7][1][0] = 6.47643e-06;
        emcdphi_mean_p1[7][1][1] = -1.14384e-05;
        emcdphi_mean_p1[7][1][2] = 5.4565e-06;
        emcdphi_mean_p1[7][1][3] = -8.56069e-07;
        emcdphi_mean_p2[0][0][0] = 3.58186e-08;
        emcdphi_mean_p2[0][0][1] = -1.12416e-08;
        emcdphi_mean_p2[0][0][2] = 1.05198e-07;
        emcdphi_mean_p2[0][0][3] = 5.35534e-08;
        emcdphi_mean_p2[0][1][0] = -4.177e-07;
        emcdphi_mean_p2[0][1][1] = 2.2011e-07;
        emcdphi_mean_p2[0][1][2] = -2.80829e-08;
        emcdphi_mean_p2[0][1][3] = -8.56857e-08;
        emcdphi_mean_p2[1][0][0] = -1.5252e-07;
        emcdphi_mean_p2[1][0][1] = 1.38989e-07;
        emcdphi_mean_p2[1][0][2] = 4.817e-08;
        emcdphi_mean_p2[1][0][3] = 5.89583e-08;
        emcdphi_mean_p2[1][1][0] = 3.09503e-07;
        emcdphi_mean_p2[1][1][1] = -4.25988e-07;
        emcdphi_mean_p2[1][1][2] = 1.43704e-07;
        emcdphi_mean_p2[1][1][3] = -1.03034e-07;
        emcdphi_mean_p2[2][0][0] = -3.92696e-07;
        emcdphi_mean_p2[2][0][1] = 7.05902e-07;
        emcdphi_mean_p2[2][0][2] = -3.50114e-07;
        emcdphi_mean_p2[2][0][3] = 1.38194e-07;
        emcdphi_mean_p2[2][1][0] = -2.61385e-07;
        emcdphi_mean_p2[2][1][1] = 3.26527e-07;
        emcdphi_mean_p2[2][1][2] = -1.99024e-07;
        emcdphi_mean_p2[2][1][3] = -5.04248e-08;
        emcdphi_mean_p2[3][0][0] = -7.35439e-07;
        emcdphi_mean_p2[3][0][1] = 1.63053e-06;
        emcdphi_mean_p2[3][0][2] = -9.71151e-07;
        emcdphi_mean_p2[3][0][3] = 2.64708e-07;
        emcdphi_mean_p2[3][1][0] = -1.72649e-08;
        emcdphi_mean_p2[3][1][1] = 6.12438e-08;
        emcdphi_mean_p2[3][1][2] = -9.79823e-08;
        emcdphi_mean_p2[3][1][3] = -6.44241e-08;
        emcdphi_mean_p2[4][0][0] = -7.78052e-07;
        emcdphi_mean_p2[4][0][1] = 1.3266e-06;
        emcdphi_mean_p2[4][0][2] = -6.64203e-07;
        emcdphi_mean_p2[4][0][3] = 1.90662e-07;
        emcdphi_mean_p2[4][1][0] = 1.13279e-07;
        emcdphi_mean_p2[4][1][1] = -4.80045e-07;
        emcdphi_mean_p2[4][1][2] = 3.48754e-07;
        emcdphi_mean_p2[4][1][3] = -1.68635e-07;
        emcdphi_mean_p2[5][0][0] = 4.2276e-09;
        emcdphi_mean_p2[5][0][1] = 1.8723e-07;
        emcdphi_mean_p2[5][0][2] = -1.51483e-07;
        emcdphi_mean_p2[5][0][3] = 1.17248e-07;
        emcdphi_mean_p2[5][1][0] = -1.82918e-07;
        emcdphi_mean_p2[5][1][1] = 4.18385e-07;
        emcdphi_mean_p2[5][1][2] = -2.98144e-07;
        emcdphi_mean_p2[5][1][3] = -2.64825e-08;
        emcdphi_mean_p2[6][0][0] = 5.60016e-07;
        emcdphi_mean_p2[6][0][1] = -9.15279e-07;
        emcdphi_mean_p2[6][0][2] = 4.64739e-07;
        emcdphi_mean_p2[6][0][3] = 2.01086e-08;
        emcdphi_mean_p2[6][1][0] = 7.74854e-07;
        emcdphi_mean_p2[6][1][1] = -1.11361e-06;
        emcdphi_mean_p2[6][1][2] = 5.46459e-07;
        emcdphi_mean_p2[6][1][3] = -1.82343e-07;
        emcdphi_mean_p2[7][0][0] = 4.13323e-08;
        emcdphi_mean_p2[7][0][1] = 9.53935e-08;
        emcdphi_mean_p2[7][0][2] = -7.85535e-08;
        emcdphi_mean_p2[7][0][3] = 1.04554e-07;
        emcdphi_mean_p2[7][1][0] = -7.1556e-08;
        emcdphi_mean_p2[7][1][1] = 7.06634e-08;
        emcdphi_mean_p2[7][1][2] = -1.32247e-08;
        emcdphi_mean_p2[7][1][3] = -9.40298e-08;

        int ichargebin = 0;
        if (charge==1) ichargebin = 1;
        double p0 = emcdphi_mean_p0[sect][ichargebin][0]+emcdphi_mean_p0[sect][ichargebin][1]/pt+emcdphi_mean_p0[sect][ichargebin][2]/(pt*pt)+emcdphi_mean_p0[sect][ichargebin][3]/(pt*pt*pt);
        double p1 = emcdphi_mean_p1[sect][ichargebin][0]+emcdphi_mean_p1[sect][ichargebin][1]/pt+emcdphi_mean_p1[sect][ichargebin][2]/(pt*pt)+emcdphi_mean_p1[sect][ichargebin][3]/(pt*pt*pt);
        double p2 = emcdphi_mean_p2[sect][ichargebin][0]+emcdphi_mean_p2[sect][ichargebin][1]/pt+emcdphi_mean_p2[sect][ichargebin][2]/(pt*pt)+emcdphi_mean_p2[sect][ichargebin][3]/(pt*pt*pt);

        return p0+p1*zed+p2*zed*zed;

    }


    double Run15Cut_noVTX::get_emcdphi_sigma_sim(int charge, int sect, double zed, double pt)
    { // should match the master recalibrator
      if (sect<0 || sect>7) return -9999;

      if (pt > 1.0) pt = 1.0;

        double emcdphi_sigma_p0[8][2][4] = {0};
        double emcdphi_sigma_p1[8][2][4] = {0};
        
        emcdphi_sigma_p0[0][0][0] = 0.000403759;
        emcdphi_sigma_p0[0][0][1] = 0.00209934;
        emcdphi_sigma_p0[0][0][2] = -0.000596314;
        emcdphi_sigma_p0[0][0][3] = 0.000125349;
        emcdphi_sigma_p0[0][1][0] = 0.00148282;
        emcdphi_sigma_p0[0][1][1] = -3.17623e-05;
        emcdphi_sigma_p0[0][1][2] = 0.000519597;
        emcdphi_sigma_p0[0][1][3] = -6.77657e-05;
        emcdphi_sigma_p0[1][0][0] = 0.00172181;
        emcdphi_sigma_p0[1][0][1] = 0.000138696;
        emcdphi_sigma_p0[1][0][2] = 0.000477643;
        emcdphi_sigma_p0[1][0][3] = -4.52801e-05;
        emcdphi_sigma_p0[1][1][0] = -0.00108645;
        emcdphi_sigma_p0[1][1][1] = 0.00441809;
        emcdphi_sigma_p0[1][1][2] = -0.00146041;
        emcdphi_sigma_p0[1][1][3] = 0.000218658;
        emcdphi_sigma_p0[2][0][0] = 0.000626628;
        emcdphi_sigma_p0[2][0][1] = 0.00144332;
        emcdphi_sigma_p0[2][0][2] = -1.4714e-05;
        emcdphi_sigma_p0[2][0][3] = -1.37661e-05;
        emcdphi_sigma_p0[2][1][0] = -0.000267445;
        emcdphi_sigma_p0[2][1][1] = 0.0025215;
        emcdphi_sigma_p0[2][1][2] = -0.000475498;
        emcdphi_sigma_p0[2][1][3] = 6.2697e-05;
        emcdphi_sigma_p0[3][0][0] = -0.00051264;
        emcdphi_sigma_p0[3][0][1] = 0.00258308;
        emcdphi_sigma_p0[3][0][2] = -0.000349097;
        emcdphi_sigma_p0[3][0][3] = -1.36527e-05;
        emcdphi_sigma_p0[3][1][0] = 0.00090999;
        emcdphi_sigma_p0[3][1][1] = 0.00117829;
        emcdphi_sigma_p0[3][1][2] = -5.56946e-05;
        emcdphi_sigma_p0[3][1][3] = 2.03067e-05;
        emcdphi_sigma_p0[4][0][0] = 0.000228318;
        emcdphi_sigma_p0[4][0][1] = 0.00175724;
        emcdphi_sigma_p0[4][0][2] = -0.00015361;
        emcdphi_sigma_p0[4][0][3] = 8.36083e-06;
        emcdphi_sigma_p0[4][1][0] = 0.00114528;
        emcdphi_sigma_p0[4][1][1] = 0.000219805;
        emcdphi_sigma_p0[4][1][2] = 0.000640533;
        emcdphi_sigma_p0[4][1][3] = -0.000148266;
        emcdphi_sigma_p0[5][0][0] = 0.000562459;
        emcdphi_sigma_p0[5][0][1] = 0.00175268;
        emcdphi_sigma_p0[5][0][2] = -0.000333833;
        emcdphi_sigma_p0[5][0][3] = 6.26533e-05;
        emcdphi_sigma_p0[5][1][0] = -0.000569009;
        emcdphi_sigma_p0[5][1][1] = 0.00344535;
        emcdphi_sigma_p0[5][1][2] = -0.0011302;
        emcdphi_sigma_p0[5][1][3] = 0.000176696;
        emcdphi_sigma_p0[6][0][0] = -0.000310274;
        emcdphi_sigma_p0[6][0][1] = 0.00315222;
        emcdphi_sigma_p0[6][0][2] = -0.000939133;
        emcdphi_sigma_p0[6][0][3] = 0.000146478;
        emcdphi_sigma_p0[6][1][0] = -0.000217551;
        emcdphi_sigma_p0[6][1][1] = 0.00275401;
        emcdphi_sigma_p0[6][1][2] = -0.000658928;
        emcdphi_sigma_p0[6][1][3] = 9.89797e-05;
        emcdphi_sigma_p0[7][0][0] = 0.000140613;
        emcdphi_sigma_p0[7][0][1] = 0.00147673;
        emcdphi_sigma_p0[7][0][2] = 8.73003e-05;
        emcdphi_sigma_p0[7][0][3] = -2.97308e-05;
        emcdphi_sigma_p0[7][1][0] = 0.000841488;
        emcdphi_sigma_p0[7][1][1] = 0.00102789;
        emcdphi_sigma_p0[7][1][2] = 8.00134e-05;
        emcdphi_sigma_p0[7][1][3] = 5.35344e-06;
        emcdphi_sigma_p1[0][0][0] = 1.52672e-07;
        emcdphi_sigma_p1[0][0][1] = -6.98911e-08;
        emcdphi_sigma_p1[0][0][2] = -4.39736e-08;
        emcdphi_sigma_p1[0][0][3] = 2.59842e-08;
        emcdphi_sigma_p1[0][1][0] = -5.54966e-07;
        emcdphi_sigma_p1[0][1][1] = 8.82815e-07;
        emcdphi_sigma_p1[0][1][2] = -4.32408e-07;
        emcdphi_sigma_p1[0][1][3] = 7.84792e-08;
        emcdphi_sigma_p1[1][0][0] = -3.57412e-07;
        emcdphi_sigma_p1[1][0][1] = 6.55762e-07;
        emcdphi_sigma_p1[1][0][2] = -4.12896e-07;
        emcdphi_sigma_p1[1][0][3] = 8.63574e-08;
        emcdphi_sigma_p1[1][1][0] = 1.58528e-07;
        emcdphi_sigma_p1[1][1][1] = -7.27741e-08;
        emcdphi_sigma_p1[1][1][2] = -8.4937e-08;
        emcdphi_sigma_p1[1][1][3] = 4.53408e-08;
        emcdphi_sigma_p1[2][0][0] = -1.51598e-07;
        emcdphi_sigma_p1[2][0][1] = 5.32013e-07;
        emcdphi_sigma_p1[2][0][2] = -4.55659e-07;
        emcdphi_sigma_p1[2][0][3] = 1.12933e-07;
        emcdphi_sigma_p1[2][1][0] = 4.69636e-07;
        emcdphi_sigma_p1[2][1][1] = -5.2632e-07;
        emcdphi_sigma_p1[2][1][2] = 1.21881e-07;
        emcdphi_sigma_p1[2][1][3] = 1.60975e-08;
        emcdphi_sigma_p1[3][0][0] = 4.18353e-08;
        emcdphi_sigma_p1[3][0][1] = 5.51275e-07;
        emcdphi_sigma_p1[3][0][2] = -6.54489e-07;
        emcdphi_sigma_p1[3][0][3] = 1.7553e-07;
        emcdphi_sigma_p1[3][1][0] = -1.17156e-07;
        emcdphi_sigma_p1[3][1][1] = 1.64472e-07;
        emcdphi_sigma_p1[3][1][2] = -1.34242e-07;
        emcdphi_sigma_p1[3][1][3] = 4.92973e-08;
        emcdphi_sigma_p1[4][0][0] = -6.63275e-07;
        emcdphi_sigma_p1[4][0][1] = 1.30439e-06;
        emcdphi_sigma_p1[4][0][2] = -8.00719e-07;
        emcdphi_sigma_p1[4][0][3] = 1.63068e-07;
        emcdphi_sigma_p1[4][1][0] = -6.50045e-07;
        emcdphi_sigma_p1[4][1][1] = 1.31086e-06;
        emcdphi_sigma_p1[4][1][2] = -8.51813e-07;
        emcdphi_sigma_p1[4][1][3] = 1.88757e-07;
        emcdphi_sigma_p1[5][0][0] = -2.01049e-07;
        emcdphi_sigma_p1[5][0][1] = 5.16878e-07;
        emcdphi_sigma_p1[5][0][2] = -4.07871e-07;
        emcdphi_sigma_p1[5][0][3] = 9.91703e-08;
        emcdphi_sigma_p1[5][1][0] = 2.1802e-07;
        emcdphi_sigma_p1[5][1][1] = -4.46434e-07;
        emcdphi_sigma_p1[5][1][2] = 2.03543e-07;
        emcdphi_sigma_p1[5][1][3] = -1.22487e-08;
        emcdphi_sigma_p1[6][0][0] = 1.80926e-07;
        emcdphi_sigma_p1[6][0][1] = -3.1868e-07;
        emcdphi_sigma_p1[6][0][2] = 7.87328e-08;
        emcdphi_sigma_p1[6][0][3] = 1.77972e-08;
        emcdphi_sigma_p1[6][1][0] = 5.48901e-07;
        emcdphi_sigma_p1[6][1][1] = -6.64894e-07;
        emcdphi_sigma_p1[6][1][2] = 1.13163e-07;
        emcdphi_sigma_p1[6][1][3] = 3.11062e-08;
        emcdphi_sigma_p1[7][0][0] = -9.77174e-08;
        emcdphi_sigma_p1[7][0][1] = 2.33569e-07;
        emcdphi_sigma_p1[7][0][2] = -2.06428e-07;
        emcdphi_sigma_p1[7][0][3] = 5.94472e-08;
        emcdphi_sigma_p1[7][1][0] = -1.87785e-07;
        emcdphi_sigma_p1[7][1][1] = 3.83154e-07;
        emcdphi_sigma_p1[7][1][2] = -3.14115e-07;
        emcdphi_sigma_p1[7][1][3] = 8.06784e-08;

        int ichargebin = 0;
        if (charge==1) ichargebin = 1;
        double p0 = emcdphi_sigma_p0[sect][ichargebin][0]+emcdphi_sigma_p0[sect][ichargebin][1]/pt+emcdphi_sigma_p0[sect][ichargebin][2]/(pt*pt)+emcdphi_sigma_p0[sect][ichargebin][3]/(pt*pt*pt);
        double p1 = emcdphi_sigma_p1[sect][ichargebin][0]+emcdphi_sigma_p1[sect][ichargebin][1]/pt+emcdphi_sigma_p1[sect][ichargebin][2]/(pt*pt)+emcdphi_sigma_p1[sect][ichargebin][3]/(pt*pt*pt);

        return p0+p1*zed*zed;
    }

    double Run15Cut_noVTX::get_emcdz_mean_sim(int charge, int sect, double theta, double pt)
    { // should match the master recalibrator
        if (sect<0 || sect>7) return -9999;

        if (pt > 1.0) pt = 1.0;

        double emcdz_mean_p0[8][2][4] = {0};
        double emcdz_mean_p1[8][2][4] = {0};
        double emcdz_mean_p2[8][2][4] = {0};

        emcdz_mean_p0[0][0][0] = -0.243756;
        emcdz_mean_p0[0][0][1] = -0.741521;
        emcdz_mean_p0[0][0][2] = 0.31406;
        emcdz_mean_p0[0][0][3] = -0.0429632;
        emcdz_mean_p0[0][1][0] = -1.5647;
        emcdz_mean_p0[0][1][1] = 0.820601;
        emcdz_mean_p0[0][1][2] = -0.315174;
        emcdz_mean_p0[0][1][3] = 0.0384655;
        emcdz_mean_p0[1][0][0] = -0.731484;
        emcdz_mean_p0[1][0][1] = -0.27643;
        emcdz_mean_p0[1][0][2] = 0.187714;
        emcdz_mean_p0[1][0][3] = -0.0321816;
        emcdz_mean_p0[1][1][0] = -0.910988;
        emcdz_mean_p0[1][1][1] = -0.0601195;
        emcdz_mean_p0[1][1][2] = 0.0715368;
        emcdz_mean_p0[1][1][3] = -0.0141772;
        emcdz_mean_p0[2][0][0] = -1.71216;
        emcdz_mean_p0[2][0][1] = 1.28619;
        emcdz_mean_p0[2][0][2] = -0.533943;
        emcdz_mean_p0[2][0][3] = 0.0703934;
        emcdz_mean_p0[2][1][0] = -0.732638;
        emcdz_mean_p0[2][1][1] = -0.283219;
        emcdz_mean_p0[2][1][2] = 0.152423;
        emcdz_mean_p0[2][1][3] = -0.0242553;
        emcdz_mean_p0[3][0][0] = -1.86132;
        emcdz_mean_p0[3][0][1] = 1.40949;
        emcdz_mean_p0[3][0][2] = -0.500538;
        emcdz_mean_p0[3][0][3] = 0.0419499;
        emcdz_mean_p0[3][1][0] = -0.631465;
        emcdz_mean_p0[3][1][1] = -0.422754;
        emcdz_mean_p0[3][1][2] = 0.226637;
        emcdz_mean_p0[3][1][3] = -0.0377721;
        emcdz_mean_p0[4][0][0] = -0.521545;
        emcdz_mean_p0[4][0][1] = -0.239479;
        emcdz_mean_p0[4][0][2] = 0.083915;
        emcdz_mean_p0[4][0][3] = -0.00792245;
        emcdz_mean_p0[4][1][0] = 0.413898;
        emcdz_mean_p0[4][1][1] = -1.41008;
        emcdz_mean_p0[4][1][2] = 0.489634;
        emcdz_mean_p0[4][1][3] = -0.0507258;
        emcdz_mean_p0[5][0][0] = -0.251594;
        emcdz_mean_p0[5][0][1] = -0.745081;
        emcdz_mean_p0[5][0][2] = 0.346839;
        emcdz_mean_p0[5][0][3] = -0.0475869;
        emcdz_mean_p0[5][1][0] = -0.777149;
        emcdz_mean_p0[5][1][1] = 0.0534813;
        emcdz_mean_p0[5][1][2] = -0.0255555;
        emcdz_mean_p0[5][1][3] = 0.00331192;
        emcdz_mean_p0[6][0][0] = 0.41776;
        emcdz_mean_p0[6][0][1] = -0.734118;
        emcdz_mean_p0[6][0][2] = 0.377985;
        emcdz_mean_p0[6][0][3] = -0.057306;
        emcdz_mean_p0[6][1][0] = 0.20955;
        emcdz_mean_p0[6][1][1] = -0.381948;
        emcdz_mean_p0[6][1][2] = 0.158597;
        emcdz_mean_p0[6][1][3] = -0.0206274;
        emcdz_mean_p0[7][0][0] = 0.214464;
        emcdz_mean_p0[7][0][1] = -0.124379;
        emcdz_mean_p0[7][0][2] = -0.0345884;
        emcdz_mean_p0[7][0][3] = 0.0191816;
        emcdz_mean_p0[7][1][0] = 0.290223;
        emcdz_mean_p0[7][1][1] = -0.383482;
        emcdz_mean_p0[7][1][2] = 0.132699;
        emcdz_mean_p0[7][1][3] = -0.0157284;
        emcdz_mean_p1[0][0][0] = 10.2863;
        emcdz_mean_p1[0][0][1] = -9.73915;
        emcdz_mean_p1[0][0][2] = 5.19154;
        emcdz_mean_p1[0][0][3] = -0.78125;
        emcdz_mean_p1[0][1][0] = 2.77595;
        emcdz_mean_p1[0][1][1] = 1.37658;
        emcdz_mean_p1[0][1][2] = 0.0800183;
        emcdz_mean_p1[0][1][3] = -0.0494877;
        emcdz_mean_p1[1][0][0] = 7.0228;
        emcdz_mean_p1[1][0][1] = -8.85207;
        emcdz_mean_p1[1][0][2] = 5.55963;
        emcdz_mean_p1[1][0][3] = -0.905473;
        emcdz_mean_p1[1][1][0] = -10.1388;
        emcdz_mean_p1[1][1][1] = 19.3491;
        emcdz_mean_p1[1][1][2] = -8.36642;
        emcdz_mean_p1[1][1][3] = 1.18312;
        emcdz_mean_p1[2][0][0] = 1.40233;
        emcdz_mean_p1[2][0][1] = 2.24965;
        emcdz_mean_p1[2][0][2] = -0.383794;
        emcdz_mean_p1[2][0][3] = 0.0173772;
        emcdz_mean_p1[2][1][0] = 1.37476;
        emcdz_mean_p1[2][1][1] = 3.03451;
        emcdz_mean_p1[2][1][2] = -0.67541;
        emcdz_mean_p1[2][1][3] = 0.0490644;
        emcdz_mean_p1[3][0][0] = 33.4626;
        emcdz_mean_p1[3][0][1] = -42.3784;
        emcdz_mean_p1[3][0][2] = 18.9911;
        emcdz_mean_p1[3][0][3] = -2.64716;
        emcdz_mean_p1[3][1][0] = -0.805483;
        emcdz_mean_p1[3][1][1] = 2.3311;
        emcdz_mean_p1[3][1][2] = 0.404059;
        emcdz_mean_p1[3][1][3] = -0.160946;
        emcdz_mean_p1[4][0][0] = 12.5194;
        emcdz_mean_p1[4][0][1] = -12.348;
        emcdz_mean_p1[4][0][2] = 5.61099;
        emcdz_mean_p1[4][0][3] = -0.77732;
        emcdz_mean_p1[4][1][0] = 13.3899;
        emcdz_mean_p1[4][1][1] = -18.5922;
        emcdz_mean_p1[4][1][2] = 10.4982;
        emcdz_mean_p1[4][1][3] = -1.8062;
        emcdz_mean_p1[5][0][0] = 1.28887;
        emcdz_mean_p1[5][0][1] = 1.78262;
        emcdz_mean_p1[5][0][2] = 0.378811;
        emcdz_mean_p1[5][0][3] = -0.172653;
        emcdz_mean_p1[5][1][0] = 5.94337;
        emcdz_mean_p1[5][1][1] = -3.82829;
        emcdz_mean_p1[5][1][2] = 1.99144;
        emcdz_mean_p1[5][1][3] = -0.296432;
        emcdz_mean_p1[6][0][0] = 7.56311;
        emcdz_mean_p1[6][0][1] = -10.0041;
        emcdz_mean_p1[6][0][2] = 6.47824;
        emcdz_mean_p1[6][0][3] = -0.995939;
        emcdz_mean_p1[6][1][0] = 2.32973;
        emcdz_mean_p1[6][1][1] = -0.409967;
        emcdz_mean_p1[6][1][2] = 1.41993;
        emcdz_mean_p1[6][1][3] = -0.211731;
        emcdz_mean_p1[7][0][0] = -10.0513;
        emcdz_mean_p1[7][0][1] = 16.8419;
        emcdz_mean_p1[7][0][2] = -6.27778;
        emcdz_mean_p1[7][0][3] = 0.881795;
        emcdz_mean_p1[7][1][0] = 0.11009;
        emcdz_mean_p1[7][1][1] = 2.47512;
        emcdz_mean_p1[7][1][2] = 0.297784;
        emcdz_mean_p1[7][1][3] = -0.0904113;
        emcdz_mean_p2[0][0][0] = -49.6207;
        emcdz_mean_p2[0][0][1] = 106.609;
        emcdz_mean_p2[0][0][2] = -56.3953;
        emcdz_mean_p2[0][0][3] = 7.9894;
        emcdz_mean_p2[0][1][0] = -47.8506;
        emcdz_mean_p2[0][1][1] = 90.7611;
        emcdz_mean_p2[0][1][2] = -46.9191;
        emcdz_mean_p2[0][1][3] = 6.95693;
        emcdz_mean_p2[1][0][0] = -132.591;
        emcdz_mean_p2[1][0][1] = 255.015;
        emcdz_mean_p2[1][0][2] = -124.639;
        emcdz_mean_p2[1][0][3] = 17.3844;
        emcdz_mean_p2[1][1][0] = 234.097;
        emcdz_mean_p2[1][1][1] = -319.402;
        emcdz_mean_p2[1][1][2] = 149.583;
        emcdz_mean_p2[1][1][3] = -22.8961;
        emcdz_mean_p2[2][0][0] = -22.1685;
        emcdz_mean_p2[2][0][1] = 54.6789;
        emcdz_mean_p2[2][0][2] = -24.4873;
        emcdz_mean_p2[2][0][3] = 2.47771;
        emcdz_mean_p2[2][1][0] = -10.1988;
        emcdz_mean_p2[2][1][1] = 16.2792;
        emcdz_mean_p2[2][1][2] = -3.40568;
        emcdz_mean_p2[2][1][3] = -1.05284;
        emcdz_mean_p2[3][0][0] = -500.709;
        emcdz_mean_p2[3][0][1] = 688.998;
        emcdz_mean_p2[3][0][2] = -286.011;
        emcdz_mean_p2[3][0][3] = 36.6342;
        emcdz_mean_p2[3][1][0] = 75.1491;
        emcdz_mean_p2[3][1][1] = -43.4529;
        emcdz_mean_p2[3][1][2] = 7.53163;
        emcdz_mean_p2[3][1][3] = -1.24185;
        emcdz_mean_p2[4][0][0] = -90.2407;
        emcdz_mean_p2[4][0][1] = 125.328;
        emcdz_mean_p2[4][0][2] = -46.0494;
        emcdz_mean_p2[4][0][3] = 4.38576;
        emcdz_mean_p2[4][1][0] = -180.513;
        emcdz_mean_p2[4][1][1] = 314.069;
        emcdz_mean_p2[4][1][2] = -157.363;
        emcdz_mean_p2[4][1][3] = 24.734;
        emcdz_mean_p2[5][0][0] = 42.942;
        emcdz_mean_p2[5][0][1] = -30.4316;
        emcdz_mean_p2[5][0][2] = 6.77512;
        emcdz_mean_p2[5][0][3] = -0.892863;
        emcdz_mean_p2[5][1][0] = -13.6197;
        emcdz_mean_p2[5][1][1] = 24.0851;
        emcdz_mean_p2[5][1][2] = -5.20243;
        emcdz_mean_p2[5][1][3] = -0.443245;
        emcdz_mean_p2[6][0][0] = -75.2205;
        emcdz_mean_p2[6][0][1] = 181.631;
        emcdz_mean_p2[6][0][2] = -96.4227;
        emcdz_mean_p2[6][0][3] = 13.9519;
        emcdz_mean_p2[6][1][0] = -71.105;
        emcdz_mean_p2[6][1][1] = 128.641;
        emcdz_mean_p2[6][1][2] = -54.2135;
        emcdz_mean_p2[6][1][3] = 5.79152;
        emcdz_mean_p2[7][0][0] = 104.526;
        emcdz_mean_p2[7][0][1] = -113.42;
        emcdz_mean_p2[7][0][2] = 49.1507;
        emcdz_mean_p2[7][0][3] = -7.84935;
        emcdz_mean_p2[7][1][0] = 69.8991;
        emcdz_mean_p2[7][1][1] = -73.0323;
        emcdz_mean_p2[7][1][2] = 31.1928;
        emcdz_mean_p2[7][1][3] = -5.197;

        int ichargebin = 0;
        if (charge==1) ichargebin = 1;
        double p0 = emcdz_mean_p0[sect][ichargebin][0]+emcdz_mean_p0[sect][ichargebin][1]/pt+emcdz_mean_p0[sect][ichargebin][2]/(pt*pt)+emcdz_mean_p0[sect][ichargebin][3]/(pt*pt*pt);
        double p1 = emcdz_mean_p1[sect][ichargebin][0]+emcdz_mean_p1[sect][ichargebin][1]/pt+emcdz_mean_p1[sect][ichargebin][2]/(pt*pt)+emcdz_mean_p1[sect][ichargebin][3]/(pt*pt*pt);
        double p2 = emcdz_mean_p2[sect][ichargebin][0]+emcdz_mean_p2[sect][ichargebin][1]/pt+emcdz_mean_p2[sect][ichargebin][2]/(pt*pt)+emcdz_mean_p2[sect][ichargebin][3]/(pt*pt*pt);

        return p0+p1*(theta-TMath::Pi()/2)+p2*(theta-TMath::Pi()/2)*(theta-TMath::Pi()/2)*(theta-TMath::Pi()/2);
    }

    double Run15Cut_noVTX::get_emcdz_sigma_sim(int charge, int sect, double theta, double pt)
    { // should match the master recalibrator
        if (sect<0 || sect>7) return -9999;

        if (pt > 1.0) pt = 1.0;

        double emcdz_sigma_p0[8][2][4] = {0};
        double emcdz_sigma_p1[8][2][4] = {0};
        double emcdz_sigma_p2[8][2][4] = {0};

        emcdz_sigma_p0[0][0][0] = 0.460831;
        emcdz_sigma_p0[0][0][1] = 2.68269;
        emcdz_sigma_p0[0][0][2] = -0.84307;
        emcdz_sigma_p0[0][0][3] = 0.10625;
        emcdz_sigma_p0[0][1][0] = 4.62748;
        emcdz_sigma_p0[0][1][1] = -2.73625;
        emcdz_sigma_p0[0][1][2] = 1.34132;
        emcdz_sigma_p0[0][1][3] = -0.169378;
        emcdz_sigma_p0[1][0][0] = 1.867;
        emcdz_sigma_p0[1][0][1] = 0.867376;
        emcdz_sigma_p0[1][0][2] = -0.0784551;
        emcdz_sigma_p0[1][0][3] = 0.00775118;
        emcdz_sigma_p0[1][1][0] = -0.505679;
        emcdz_sigma_p0[1][1][1] = 4.51209;
        emcdz_sigma_p0[1][1][2] = -1.72683;
        emcdz_sigma_p0[1][1][3] = 0.239302;
        emcdz_sigma_p0[2][0][0] = 1.78722;
        emcdz_sigma_p0[2][0][1] = 1.30759;
        emcdz_sigma_p0[2][0][2] = -0.345536;
        emcdz_sigma_p0[2][0][3] = 0.045939;
        emcdz_sigma_p0[2][1][0] = 1.48489;
        emcdz_sigma_p0[2][1][1] = 1.49466;
        emcdz_sigma_p0[2][1][2] = -0.373167;
        emcdz_sigma_p0[2][1][3] = 0.0470066;
        emcdz_sigma_p0[3][0][0] = -4.39979;
        emcdz_sigma_p0[3][0][1] = 9.77105;
        emcdz_sigma_p0[3][0][2] = -3.90433;
        emcdz_sigma_p0[3][0][3] = 0.488852;
        emcdz_sigma_p0[3][1][0] = 2.71997;
        emcdz_sigma_p0[3][1][1] = -0.123584;
        emcdz_sigma_p0[3][1][2] = 0.307201;
        emcdz_sigma_p0[3][1][3] = -0.0453494;
        emcdz_sigma_p0[4][0][0] = 0.896916;
        emcdz_sigma_p0[4][0][1] = 2.54903;
        emcdz_sigma_p0[4][0][2] = -0.873793;
        emcdz_sigma_p0[4][0][3] = 0.117794;
        emcdz_sigma_p0[4][1][0] = 3.58683;
        emcdz_sigma_p0[4][1][1] = -1.91366;
        emcdz_sigma_p0[4][1][2] = 1.28425;
        emcdz_sigma_p0[4][1][3] = -0.222655;
        emcdz_sigma_p0[5][0][0] = 0.797806;
        emcdz_sigma_p0[5][0][1] = 2.55752;
        emcdz_sigma_p0[5][0][2] = -0.873593;
        emcdz_sigma_p0[5][0][3] = 0.118921;
        emcdz_sigma_p0[5][1][0] = 2.4882;
        emcdz_sigma_p0[5][1][1] = 0.247966;
        emcdz_sigma_p0[5][1][2] = 0.111477;
        emcdz_sigma_p0[5][1][3] = -0.0166959;
        emcdz_sigma_p0[6][0][0] = 1.58461;
        emcdz_sigma_p0[6][0][1] = 2.0607;
        emcdz_sigma_p0[6][0][2] = -0.67257;
        emcdz_sigma_p0[6][0][3] = 0.0945207;
        emcdz_sigma_p0[6][1][0] = 2.92105;
        emcdz_sigma_p0[6][1][1] = 0.0871324;
        emcdz_sigma_p0[6][1][2] = 0.215831;
        emcdz_sigma_p0[6][1][3] = -0.0268271;
        emcdz_sigma_p0[7][0][0] = 3.40011;
        emcdz_sigma_p0[7][0][1] = -1.22792;
        emcdz_sigma_p0[7][0][2] = 0.909729;
        emcdz_sigma_p0[7][0][3] = -0.132852;
        emcdz_sigma_p0[7][1][0] = 3.6028;
        emcdz_sigma_p0[7][1][1] = -0.657102;
        emcdz_sigma_p0[7][1][2] = 0.39579;
        emcdz_sigma_p0[7][1][3] = -0.0319265;
        emcdz_sigma_p1[0][0][0] = -7.99699;
        emcdz_sigma_p1[0][0][1] = 11.6399;
        emcdz_sigma_p1[0][0][2] = -5.06934;
        emcdz_sigma_p1[0][0][3] = 0.677023;
        emcdz_sigma_p1[0][1][0] = -3.34555;
        emcdz_sigma_p1[0][1][1] = 7.01669;
        emcdz_sigma_p1[0][1][2] = -3.94649;
        emcdz_sigma_p1[0][1][3] = 0.650081;
        emcdz_sigma_p1[1][0][0] = -1.39957;
        emcdz_sigma_p1[1][0][1] = 2.35199;
        emcdz_sigma_p1[1][0][2] = -1.379;
        emcdz_sigma_p1[1][0][3] = 0.24503;
        emcdz_sigma_p1[1][1][0] = -0.209587;
        emcdz_sigma_p1[1][1][1] = 1.56371;
        emcdz_sigma_p1[1][1][2] = -1.10732;
        emcdz_sigma_p1[1][1][3] = 0.194401;
        emcdz_sigma_p1[2][0][0] = 2.11898;
        emcdz_sigma_p1[2][0][1] = -3.77023;
        emcdz_sigma_p1[2][0][2] = 1.99704;
        emcdz_sigma_p1[2][0][3] = -0.324902;
        emcdz_sigma_p1[2][1][0] = -2.56304;
        emcdz_sigma_p1[2][1][1] = 3.35244;
        emcdz_sigma_p1[2][1][2] = -1.40681;
        emcdz_sigma_p1[2][1][3] = 0.187952;
        emcdz_sigma_p1[3][0][0] = 0.108806;
        emcdz_sigma_p1[3][0][1] = 0.0302297;
        emcdz_sigma_p1[3][0][2] = -0.490016;
        emcdz_sigma_p1[3][0][3] = 0.181818;
        emcdz_sigma_p1[3][1][0] = 6.00737;
        emcdz_sigma_p1[3][1][1] = -8.16289;
        emcdz_sigma_p1[3][1][2] = 3.48582;
        emcdz_sigma_p1[3][1][3] = -0.466816;
        emcdz_sigma_p1[4][0][0] = -2.56991;
        emcdz_sigma_p1[4][0][1] = 3.64955;
        emcdz_sigma_p1[4][0][2] = -1.49672;
        emcdz_sigma_p1[4][0][3] = 0.186419;
        emcdz_sigma_p1[4][1][0] = -9.50884;
        emcdz_sigma_p1[4][1][1] = 15.3018;
        emcdz_sigma_p1[4][1][2] = -7.06748;
        emcdz_sigma_p1[4][1][3] = 0.969373;
        emcdz_sigma_p1[5][0][0] = 2.2622;
        emcdz_sigma_p1[5][0][1] = -3.79885;
        emcdz_sigma_p1[5][0][2] = 1.80735;
        emcdz_sigma_p1[5][0][3] = -0.249938;
        emcdz_sigma_p1[5][1][0] = -3.21827;
        emcdz_sigma_p1[5][1][1] = 5.73846;
        emcdz_sigma_p1[5][1][2] = -2.85317;
        emcdz_sigma_p1[5][1][3] = 0.42704;
        emcdz_sigma_p1[6][0][0] = -2.43506;
        emcdz_sigma_p1[6][0][1] = 3.53748;
        emcdz_sigma_p1[6][0][2] = -1.54192;
        emcdz_sigma_p1[6][0][3] = 0.206206;
        emcdz_sigma_p1[6][1][0] = -5.94447;
        emcdz_sigma_p1[6][1][1] = 9.14076;
        emcdz_sigma_p1[6][1][2] = -3.97974;
        emcdz_sigma_p1[6][1][3] = 0.523469;
        emcdz_sigma_p1[7][0][0] = -4.19677;
        emcdz_sigma_p1[7][0][1] = 5.44931;
        emcdz_sigma_p1[7][0][2] = -2.29052;
        emcdz_sigma_p1[7][0][3] = 0.303734;
        emcdz_sigma_p1[7][1][0] = 4.6467;
        emcdz_sigma_p1[7][1][1] = -5.4661;
        emcdz_sigma_p1[7][1][2] = 2.12836;
        emcdz_sigma_p1[7][1][3] = -0.269333;
        emcdz_sigma_p2[0][0][0] = 52.5259;
        emcdz_sigma_p2[0][0][1] = -63.6703;
        emcdz_sigma_p2[0][0][2] = 24.6562;
        emcdz_sigma_p2[0][0][3] = -3.04445;
        emcdz_sigma_p2[0][1][0] = -25.6121;
        emcdz_sigma_p2[0][1][1] = 32.6797;
        emcdz_sigma_p2[0][1][2] = -12.3475;
        emcdz_sigma_p2[0][1][3] = 1.46029;
        emcdz_sigma_p2[1][0][0] = 11.2334;
        emcdz_sigma_p2[1][0][1] = -16.4238;
        emcdz_sigma_p2[1][0][2] = 7.8168;
        emcdz_sigma_p2[1][0][3] = -1.09368;
        emcdz_sigma_p2[1][1][0] = 55.5664;
        emcdz_sigma_p2[1][1][1] = -79.1884;
        emcdz_sigma_p2[1][1][2] = 34.3708;
        emcdz_sigma_p2[1][1][3] = -4.60316;
        emcdz_sigma_p2[2][0][0] = 26.4233;
        emcdz_sigma_p2[2][0][1] = -39.5313;
        emcdz_sigma_p2[2][0][2] = 17.0208;
        emcdz_sigma_p2[2][0][3] = -2.17473;
        emcdz_sigma_p2[2][1][0] = 18.4406;
        emcdz_sigma_p2[2][1][1] = -26.6987;
        emcdz_sigma_p2[2][1][2] = 10.9675;
        emcdz_sigma_p2[2][1][3] = -1.25645;
        emcdz_sigma_p2[3][0][0] = -0.0197867;
        emcdz_sigma_p2[3][0][1] = -0.0309868;
        emcdz_sigma_p2[3][0][2] = -0.0235165;
        emcdz_sigma_p2[3][0][3] = 0.242099;
        emcdz_sigma_p2[3][1][0] = -11.2611;
        emcdz_sigma_p2[3][1][1] = 11.5276;
        emcdz_sigma_p2[3][1][2] = -4.13982;
        emcdz_sigma_p2[3][1][3] = 0.657101;
        emcdz_sigma_p2[4][0][0] = 7.00785;
        emcdz_sigma_p2[4][0][1] = -8.44112;
        emcdz_sigma_p2[4][0][2] = 2.79324;
        emcdz_sigma_p2[4][0][3] = -0.223983;
        emcdz_sigma_p2[4][1][0] = -28.9171;
        emcdz_sigma_p2[4][1][1] = 52.1424;
        emcdz_sigma_p2[4][1][2] = -28.1235;
        emcdz_sigma_p2[4][1][3] = 4.87855;
        emcdz_sigma_p2[5][0][0] = 18.4121;
        emcdz_sigma_p2[5][0][1] = -25.5267;
        emcdz_sigma_p2[5][0][2] = 10.7189;
        emcdz_sigma_p2[5][0][3] = -1.30767;
        emcdz_sigma_p2[5][1][0] = 1.56157;
        emcdz_sigma_p2[5][1][1] = 5.59118;
        emcdz_sigma_p2[5][1][2] = -5.14919;
        emcdz_sigma_p2[5][1][3] = 1.02476;
        emcdz_sigma_p2[6][0][0] = 4.13906;
        emcdz_sigma_p2[6][0][1] = -16.8008;
        emcdz_sigma_p2[6][0][2] = 9.44279;
        emcdz_sigma_p2[6][0][3] = -1.30347;
        emcdz_sigma_p2[6][1][0] = 13.3927;
        emcdz_sigma_p2[6][1][1] = -16.867;
        emcdz_sigma_p2[6][1][2] = 5.83239;
        emcdz_sigma_p2[6][1][3] = -0.488864;
        emcdz_sigma_p2[7][0][0] = -23.183;
        emcdz_sigma_p2[7][0][1] = 37.7066;
        emcdz_sigma_p2[7][0][2] = -16.0531;
        emcdz_sigma_p2[7][0][3] = 2.00521;
        emcdz_sigma_p2[7][1][0] = -8.97715;
        emcdz_sigma_p2[7][1][1] = 9.77322;
        emcdz_sigma_p2[7][1][2] = -3.25573;
        emcdz_sigma_p2[7][1][3] = 0.398958;

        int ichargebin = 0;
        if (charge==1) ichargebin = 1;
        double p0 = emcdz_sigma_p0[sect][ichargebin][0]+emcdz_sigma_p0[sect][ichargebin][1]/pt+emcdz_sigma_p0[sect][ichargebin][2]/(pt*pt)+emcdz_sigma_p0[sect][ichargebin][3]/(pt*pt*pt);
        double p1 = emcdz_sigma_p1[sect][ichargebin][0]+emcdz_sigma_p1[sect][ichargebin][1]/pt+emcdz_sigma_p1[sect][ichargebin][2]/(pt*pt)+emcdz_sigma_p1[sect][ichargebin][3]/(pt*pt*pt);
        double p2 = emcdz_sigma_p2[sect][ichargebin][0]+emcdz_sigma_p2[sect][ichargebin][1]/pt+emcdz_sigma_p2[sect][ichargebin][2]/(pt*pt)+emcdz_sigma_p2[sect][ichargebin][3]/(pt*pt*pt);

        return p0+p1*(theta-TMath::Pi()/2)+p2*(theta-TMath::Pi()/2)*(theta-TMath::Pi()/2);
    }
    
     float Run15Cut_noVTX::get_stoch2(float ecore, float ecent, float chi2)
     {
        return (0.3+4*exp(-ecore/ecent))*(1.9-0.67*chi2);
     }
     
    bool Run15Cut_noVTX::applyEventCut(PHCompositeNode *topNode)
    {
        //===================================================================
        //                      BBCZ trigger selection
        //===================================================================
        
        recoConsts* rc =  recoConsts::instance();
        int TRIGGERBIT = rc->get_IntFlag("TRIGGER_BIT", 4);
      
        TrigLvl1* _Trig_ptr = findNode::getClass<TrigLvl1>(topNode, "TrigLvl1");
        if ( !_Trig_ptr )
        {
            std::cout << PHWHERE << "can't find TrigLvl1 Node" << std::endl;
            return false; // exit(1);
        }
        
        int trigscaled_on = 0;

	    trigscaled_on = (_Trig_ptr->get_lvl1_trigscaled_bit(TRIGGERBIT));

        if ( !trigscaled_on) return false;
        
        
        //=================================================================================
        //           select events that have at least one e+/e- or at least a cluster
        //=================================================================================
        PHCentralTrack* d_trk = findNode::getClass<PHCentralTrack>(topNode,"PHCentralTrack");
        if( !d_trk )
        {
            std::cout<<"can't find PHCentraltrack "<<std::endl;
            return 0; // exit(1);
        }

        emcClusterContainer *emccont = findNode::getClass<emcClusterContainer>(topNode, "emcClusterContainer");
        if( !emccont )
        {
            std::cout<<"can't find emcClusterContainer "<<std::endl;
            return 0;//exit(1);
        }

        int ntrack = 0, ncluster = 0;
        for (int itrk_reco = 0; itrk_reco < int( d_trk->get_npart() ); ++itrk_reco){
                		
            if ( applySingleCut(d_trk, itrk_reco) ){
                ntrack++;
            }
        }

        for (int iclus = 0; iclus < int( emccont->size() ); iclus++){
            emcClusterContent* emc = emccont->getCluster(iclus);
            if ( applyClusterCut(emc) ){ 
                ncluster++;
            }
        }

        if ( ntrack == 0 && ncluster == 0 ) return false;

        return true;
    }
    
    
    bool Run15Cut_noVTX::applySingleCut(PHCentralTrack* d_trk, int itrk)
    {
        // find out running mode

      /*
        recoConsts* rc =  recoConsts::instance();
        int mode = rc->get_IntFlag("RD_TO_MC");
        int syst = rc->get_IntFlag("RD_SYSTEM_SELECTION");
      */
        double px = d_trk->get_px(itrk);
        double py = d_trk->get_py(itrk);
        //double pz = d_trk->get_pz(itrk);
	//        double ecore = d_trk->get_ecore(itrk);
        //double p = sqrt( px*px + py*py + pz*pz );
        double pT = sqrt(px*px + py*py);
        
	    /*
	    int sect = -9999;
        d_trk->get_dcarm(itrk) == 0 ? sect = 7 - d_trk->get_sect(itrk) : sect = d_trk->get_sect(itrk);
        
        double dep = -9999;
        if(mode > 0) dep = (ecore/p - get_eoverp_mean_sim(sect, pT))/get_eoverp_sigma_sim(sect, pT); 
        if(mode == 0 && syst == 0) dep = (ecore/p - get_eoverp_mean_pp200(sect, pT))/get_eoverp_sigma_pp200(sect, pT); 
        if(mode == 0 && syst == 1) dep = (ecore/p - get_eoverp_mean_pAu200(sect, pT))/get_eoverp_sigma_pAu200(sect, pT); 
        if(dep < -9999) return false;

        if (mode==0)
        {
          d_trk->set_emcsdphi_e( itrk, (d_trk->get_emcdphi(itrk)-get_emcdphi_mean_data(d_trk->get_charge(itrk),sect,d_trk->get_zed(itrk),pT))/get_emcdphi_sigma_data(d_trk->get_charge(itrk),sect,d_trk->get_zed(itrk),pT) );
          d_trk->set_emcsdz_e( itrk, (d_trk->get_emcdz(itrk)-get_emcdz_mean_data(d_trk->get_charge(itrk),sect,d_trk->get_the0(itrk),pT))/get_emcdz_sigma_data(d_trk->get_charge(itrk),sect,d_trk->get_the0(itrk),pT) );
        }
        else
        {
          d_trk->set_emcsdphi_e( itrk, (d_trk->get_emcdphi(itrk)-get_emcdphi_mean_sim(d_trk->get_charge(itrk),sect,d_trk->get_zed(itrk),pT))/get_emcdphi_sigma_sim(d_trk->get_charge(itrk),sect,d_trk->get_zed(itrk),pT) );
          d_trk->set_emcsdz_e( itrk, (d_trk->get_emcdz(itrk)-get_emcdz_mean_sim(d_trk->get_charge(itrk),sect,d_trk->get_the0(itrk),pT))/get_emcdz_sigma_sim(d_trk->get_charge(itrk),sect,d_trk->get_the0(itrk),pT) );
        }
        
      */
        bool pass_quality0 = true, pass_quality1 = true, pass_quality2 = true;
        if ( QUALITY[0]>-99 && d_trk->get_quality(itrk)!=QUALITY[0] ) pass_quality0 = false;
        if ( QUALITY[1]>-99 && d_trk->get_quality(itrk)!=QUALITY[1] ) pass_quality1 = false;
        if ( QUALITY[2]>-99 && d_trk->get_quality(itrk)!=QUALITY[2] ) pass_quality2 = false;
        if ( !pass_quality0 && !pass_quality1 && !pass_quality2 ) return false;
        
        if ( Z_GLOBAL>-99 && fabs(d_trk->get_zed(itrk))>=Z_GLOBAL ) return false;
        
        if ( E_PT>-99 && pT<=E_PT ) return false;
        if ( N0>-99 && d_trk->get_n0(itrk)<N0 ) return false; 
	// if ( EOVERP>-99 && ecore/p <= EOVERP ) return false;  
        
	    
	if ( DISP>-99 && d_trk->get_disp(itrk)>=DISP ) return false;
        if ( CHI2_NPE0>-99 && (d_trk->get_chi2(itrk)/d_trk->get_npe0(itrk))>=CHI2_NPE0 ) return false;
        
        if ( EMCDPHI>-99 && fabs(d_trk->get_emcdphi(itrk))>=EMCDPHI ) return false;
        if ( EMCDZ>-99 && fabs(d_trk->get_emcdz(itrk))>=EMCDZ ) return false;
        if ( EMCSDPHI>-99 && fabs(d_trk->get_emcsdphi_e(itrk))>=EMCSDPHI ) return false; 
        if ( EMCSDZ>-99 && fabs(d_trk->get_emcsdz_e(itrk))>=EMCSDZ ) return false; 
        
        if ( PROB>-99 && d_trk->get_prob(itrk)<=PROB ) return false;
        
        // if ( DEP[0]>-99 && dep<=DEP[0] ) return false;
        // if ( DEP[1]>-99 && dep>=DEP[1] ) return false;
        

        return true;
    }
    
    bool Run15Cut_noVTX::applyClusterCut(emcClusterContent* emc)
    {         
        
        if (EMC_PROB > -99 && fabs(emc->prob_photon()) <= EMC_PROB) return false;
        if (EMC_ECORE > -99 && emc->ecore() <= EMC_ECORE) return false;
        if (EMC_CHI2 > -99 && emc->chi2() >= EMC_CHI2) return false;
        
        return true;
    }
    
}
