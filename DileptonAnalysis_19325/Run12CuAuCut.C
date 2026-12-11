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
#include "Run12CuAuCut.h"

#include "TOAD.h"
#include <iostream>
#include <fstream>



static const double Me = 0.000510998918;  //Particle Data Group 7-25-2004
static const double Me2 = Me*Me;
static const double c = 299792458;

static const unsigned int BBCLL1_narr = 0x00000004;
static const unsigned int BBCLL1_wide = 0x00000002;
//static const unsigned int ERTLL1_E_BBCLL1_narr = 0x00001000;

ClassImp(DileptonAnalysis::Run12CuAuCut)

using namespace std;

using namespace DileptonAnalysis;


namespace DileptonAnalysis
{

   void Run12CuAuCut::read_in_emcmap()
    {
        
        std::cout << "Loading EMCal deadmap for Cu+Au@200" << std::endl;
        
        TOAD toad_loader("PhotonConversionAnalysis");
        std::string fname_CuAu = toad_loader.location("Run12CuAuEMCal_deadmap.txt");
        

       
            std::ifstream readmap( fname_CuAu.c_str() ); 
            std::cout << fname_CuAu.c_str() << std::endl;
        
            if ( !readmap.is_open() )
            {
                std::cout<<"Abort. Fail to read in emc map: "<<fname_CuAu<<std::endl;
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
  
  
  
    double Run12CuAuCut::get_eoverp_mean(int sect, double pt)
    { // should match the master recalibrator
        if (sect<0 || sect>7) return -9999;
        if (pt > 6.0) pt = 6.0;

        float eoverp_mean[8][5];

        eoverp_mean[0][0]=0.970541;
        eoverp_mean[0][1]=-0.549368;
	eoverp_mean[0][2]=0.336779;
	eoverp_mean[1][0]=0.94872;
	eoverp_mean[1][1]=-0.302627;
	eoverp_mean[1][2]=0.29242;
	eoverp_mean[2][0]=0.962202;
	eoverp_mean[2][1]=-0.327711;
	eoverp_mean[2][2]=0.274385;
	eoverp_mean[3][0]=0.970836;
	eoverp_mean[3][1]=-0.331564;
	eoverp_mean[3][2]=0.264569;
	eoverp_mean[4][0]=0.975738;
	eoverp_mean[4][1]=-0.336628;
	eoverp_mean[4][2]=0.272808;
	eoverp_mean[5][0]=0.974239;
	eoverp_mean[5][1]=-0.291178;
	eoverp_mean[5][2]=0.244096;
	eoverp_mean[6][0]=3.66669e+06;
	eoverp_mean[6][1]=-8.5527e+07;
	eoverp_mean[6][2]=3.24236e+08;
	eoverp_mean[6][3]=-6.82052e+07;
	eoverp_mean[6][4]=3.23884e+08;
	eoverp_mean[7][0]=3.60632e+06;
	eoverp_mean[7][1]=-7.69281e+07;
	eoverp_mean[7][2]=3.6774e+08;
	eoverp_mean[7][3]=-5.55714e+07;
	eoverp_mean[7][4]=3.63805e+08;


        if (sect<6)
        { // PbSc
            return eoverp_mean[sect][0]*pow(1+exp((eoverp_mean[sect][1]-pt)/eoverp_mean[sect][2]),-1);
        }
//        else
	return (eoverp_mean[sect][0]+eoverp_mean[sect][1]*pt+eoverp_mean[sect][2]*pt*pt)/(1+eoverp_mean[sect][3]*pt+eoverp_mean[sect][4]*pt*pt);
    }
    
    double Run12CuAuCut::get_eoverp_sigma(int sect, double pt)
    { // should match the master recalibrator
        if (sect<0 || sect>7) return -9999;
        if (pt > 6.0) pt = 6.0;

        float eoverp_sigma[8][5];

        eoverp_sigma[0][0]=0.119576;
	eoverp_sigma[0][1]=-0.131439;
	eoverp_sigma[0][2]=0.912536;
	eoverp_sigma[0][3]=-3.51069;
	eoverp_sigma[0][4]=12.5269;
	eoverp_sigma[1][0]=-7.30085;
	eoverp_sigma[1][1]=19.5094;
	eoverp_sigma[1][2]=72.438;
	eoverp_sigma[1][3]=-231.345;
	eoverp_sigma[1][4]=1089.7;
	eoverp_sigma[2][0]=-0.815077;
	eoverp_sigma[2][1]=2.3585;
	eoverp_sigma[2][2]=10.652;
	eoverp_sigma[2][3]=-35.7295;
	eoverp_sigma[2][4]=167.209;
	eoverp_sigma[3][0]=0.112098;
	eoverp_sigma[3][1]=-0.17746;
	eoverp_sigma[3][2]=1.02894;
	eoverp_sigma[3][3]=-4.39491;
	eoverp_sigma[3][4]=13.8522;
	eoverp_sigma[4][0]=0.0785902;
	eoverp_sigma[4][1]=0.0605162;
	eoverp_sigma[4][2]=1.23036;
	eoverp_sigma[4][3]=-4.71193;
	eoverp_sigma[4][4]=19.1592;
	eoverp_sigma[5][0]=-0.664044;
	eoverp_sigma[5][1]=1.63152;
	eoverp_sigma[5][2]=8.77632;
	eoverp_sigma[5][3]=-32.0641;
	eoverp_sigma[5][4]=140.177;
	eoverp_sigma[6][0]=-0.515824;
	eoverp_sigma[6][1]=0.81908;
	eoverp_sigma[6][2]=5.99839;
	eoverp_sigma[6][3]=-26.7534;
	eoverp_sigma[6][4]=96.1289;
	eoverp_sigma[7][0]=0.154874;
	eoverp_sigma[7][1]=-0.213376;
	eoverp_sigma[7][2]=0.703877;
	eoverp_sigma[7][3]=-2.97777;
	eoverp_sigma[7][4]=9.31842;



        return (eoverp_sigma[sect][0]+eoverp_sigma[sect][1]*pt+eoverp_sigma[sect][2]*pt*pt)/(1+eoverp_sigma[sect][3]*pt+eoverp_sigma[sect][4]*pt*pt);
    }
    
    double Run12CuAuCut::get_eoverp_mean_sim(int sect, double pt)
    { // should match the master recalibrator
        if (sect<0 || sect>7) return -9999;
        if (pt > 6.0) pt = 6.0;

        float eoverp_mean_sim[8][5];

        eoverp_mean_sim[0][0]=0.924835;
        eoverp_mean_sim[0][1]=-0.414543;
        eoverp_mean_sim[0][2]=0.226163;
        eoverp_mean_sim[1][0]=0.925915;
        eoverp_mean_sim[1][1]=-0.5985;
        eoverp_mean_sim[1][2]=0.397613;
        eoverp_mean_sim[2][0]=0.916801;
        eoverp_mean_sim[2][1]=-0.598776;
        eoverp_mean_sim[2][2]=0.327873;
        eoverp_mean_sim[3][0]=0.922755;
        eoverp_mean_sim[3][1]=-0.585252;
        eoverp_mean_sim[3][2]=0.28524;
        eoverp_mean_sim[4][0]=0.92686;
        eoverp_mean_sim[4][1]=-0.479231;
        eoverp_mean_sim[4][2]=0.27638;
        eoverp_mean_sim[5][0]=0.917561;
        eoverp_mean_sim[5][1]=-0.426087;
        eoverp_mean_sim[5][2]=0.262899;
        eoverp_mean_sim[6][0]=-0.0270454;
        eoverp_mean_sim[6][1]=18.2815;
        eoverp_mean_sim[6][2]=-2.41473;
        eoverp_mean_sim[6][3]=19.2722;
        eoverp_mean_sim[6][4]=-2.56341;
        eoverp_mean_sim[7][0]=1.31958;
        eoverp_mean_sim[7][1]=-16.7611;
        eoverp_mean_sim[7][2]=77.8678;
        eoverp_mean_sim[7][3]=-14.9896;
        eoverp_mean_sim[7][4]=83.1792;



        if (sect<6)
        { // PbSc
            return eoverp_mean_sim[sect][0]*pow(1+exp((eoverp_mean_sim[sect][1]-pt)/eoverp_mean_sim[sect][2]),-1);
        }
//        else
	return (eoverp_mean_sim[sect][0]+eoverp_mean_sim[sect][1]*pt+eoverp_mean_sim[sect][2]*pt*pt)/(1+eoverp_mean_sim[sect][3]*pt+eoverp_mean_sim[sect][4]*pt*pt);
    }
    
    double Run12CuAuCut::get_eoverp_sigma_sim(int sect, double pt)
    { // should match the master recalibrator
        if (sect<0 || sect>7) return -9999;
        if (pt > 6.0) pt = 6.0;

        float eoverp_sigma_sim[8][5];

        eoverp_sigma_sim[0][0]=0.402692;
	eoverp_sigma_sim[0][1]=0.507609;
	eoverp_sigma_sim[0][2]=-0.0622872;
	eoverp_sigma_sim[0][3]=10.3678;
	eoverp_sigma_sim[0][4]=-1.20954;
	eoverp_sigma_sim[1][0]=0.45969;
	eoverp_sigma_sim[1][1]=0.521921;
	eoverp_sigma_sim[1][2]=-0.0623287;
	eoverp_sigma_sim[1][3]=10.1224;
	eoverp_sigma_sim[1][4]=-1.12942;
	eoverp_sigma_sim[2][0]=0.0802905;
	eoverp_sigma_sim[2][1]=0.264488;
	eoverp_sigma_sim[2][2]=1.01362;
	eoverp_sigma_sim[2][3]=-2.35446;
	eoverp_sigma_sim[2][4]=16.6098;
	eoverp_sigma_sim[3][0]=0.088049;
	eoverp_sigma_sim[3][1]=0.132704;
	eoverp_sigma_sim[3][2]=0.85136;
	eoverp_sigma_sim[3][3]=-2.55648;
	eoverp_sigma_sim[3][4]=13.9394;
	eoverp_sigma_sim[4][0]=0.247139;
	eoverp_sigma_sim[4][1]=0.150243;
	eoverp_sigma_sim[4][2]=-0.00175243;
	eoverp_sigma_sim[4][3]=3.87675;
	eoverp_sigma_sim[4][4]=-0.221524;
	eoverp_sigma_sim[5][0]=0.31474;
	eoverp_sigma_sim[5][1]=0.316098;
	eoverp_sigma_sim[5][2]=0.0609847;
	eoverp_sigma_sim[5][3]=6.45162;
	eoverp_sigma_sim[5][4]=0.762395;
	eoverp_sigma_sim[6][0]=0.202287;
	eoverp_sigma_sim[6][1]=0.356496;
	eoverp_sigma_sim[6][2]=0.0465312;
	eoverp_sigma_sim[6][3]=6.05024;
	eoverp_sigma_sim[6][4]=0.39253;
	eoverp_sigma_sim[7][0]=0.412747;
	eoverp_sigma_sim[7][1]=1.14253;
	eoverp_sigma_sim[7][2]=1.32055;
	eoverp_sigma_sim[7][3]=16.9181;
	eoverp_sigma_sim[7][4]=16.675;




        return (eoverp_sigma_sim[sect][0]+eoverp_sigma_sim[sect][1]*pt+eoverp_sigma_sim[sect][2]*pt*pt)/(1+eoverp_sigma_sim[sect][3]*pt+eoverp_sigma_sim[sect][4]*pt*pt);
    }

    double Run12CuAuCut::get_emcdphi_mean_data(int charge, int sect, double zed, double pt)
    { // should match the master recalibrator
      if (sect<0 || sect>7) return -9999;

      if (pt > 1.0) pt = 1.0;

        double emcdphi_mean_p0[8][2][4] = {0};
        double emcdphi_mean_p1[8][2][4] = {0};
        double emcdphi_mean_p2[8][2][4] = {0};

        emcdphi_mean_p0[0][0][0] = -0.00359082;
        emcdphi_mean_p0[0][0][1] = -0.00198761;
        emcdphi_mean_p0[0][0][2] = -8.05358e-05;
        emcdphi_mean_p0[0][0][3] = 2.49596e-05;
        emcdphi_mean_p0[0][1][0] = -0.00269172;
        emcdphi_mean_p0[0][1][1] = 0.00239047;
        emcdphi_mean_p0[0][1][2] = -1.62621e-05;
        emcdphi_mean_p0[0][1][3] = -7.80014e-06;
        emcdphi_mean_p0[1][0][0] = -0.00302544;
        emcdphi_mean_p0[1][0][1] = -0.00227026;
        emcdphi_mean_p0[1][0][2] = -0.000339148;
        emcdphi_mean_p0[1][0][3] = 0.000103995;
        emcdphi_mean_p0[1][1][0] = -0.00261008;
        emcdphi_mean_p0[1][1][1] = 0.00338854;
        emcdphi_mean_p0[1][1][2] = -0.000492068;
        emcdphi_mean_p0[1][1][3] = 5.36491e-05;
        emcdphi_mean_p0[2][0][0] = -0.00209138;
        emcdphi_mean_p0[2][0][1] = -0.00292028;
        emcdphi_mean_p0[2][0][2] = 0.000294135;
        emcdphi_mean_p0[2][0][3] = -3.78151e-05;
        emcdphi_mean_p0[2][1][0] = -0.00136322;
        emcdphi_mean_p0[2][1][1] = 0.00229104;
        emcdphi_mean_p0[2][1][2] = 0.000185846;
        emcdphi_mean_p0[2][1][3] = -4.95826e-05;
        emcdphi_mean_p0[3][0][0] = -0.00103179;
        emcdphi_mean_p0[3][0][1] = -0.000446744;
        emcdphi_mean_p0[3][0][2] = -0.00138529;
        emcdphi_mean_p0[3][0][3] = 0.0002131;
        emcdphi_mean_p0[3][1][0] = 0.000592382;
        emcdphi_mean_p0[3][1][1] = 0.00233665;
        emcdphi_mean_p0[3][1][2] = -3.77652e-06;
        emcdphi_mean_p0[3][1][3] = -1.91086e-05;
        emcdphi_mean_p0[4][0][0] = 0.00292812;
        emcdphi_mean_p0[4][0][1] = -0.00227488;
        emcdphi_mean_p0[4][0][2] = -2.74859e-05;
        emcdphi_mean_p0[4][0][3] = 1.18118e-05;
        emcdphi_mean_p0[4][1][0] = 0.00387355;
        emcdphi_mean_p0[4][1][1] = 0.0016549;
        emcdphi_mean_p0[4][1][2] = 0.000602924;
        emcdphi_mean_p0[4][1][3] = -0.000105167;
        emcdphi_mean_p0[5][0][0] = 0.00109928;
        emcdphi_mean_p0[5][0][1] = -0.00224224;
        emcdphi_mean_p0[5][0][2] = -0.000140495;
        emcdphi_mean_p0[5][0][3] = 3.08831e-05;
        emcdphi_mean_p0[5][1][0] = 0.00195643;
        emcdphi_mean_p0[5][1][1] = 0.00245898;
        emcdphi_mean_p0[5][1][2] = -8.7862e-05;
        emcdphi_mean_p0[5][1][3] = 5.68116e-06;
        emcdphi_mean_p0[6][0][0] = 0.00124398;
        emcdphi_mean_p0[6][0][1] = -0.00528897;
        emcdphi_mean_p0[6][0][2] = 0.000288446;
        emcdphi_mean_p0[6][0][3] = -3.76833e-05;
        emcdphi_mean_p0[6][1][0] = 0.00232931;
        emcdphi_mean_p0[6][1][1] = 0.00468572;
        emcdphi_mean_p0[6][1][2] = 0.000196959;
        emcdphi_mean_p0[6][1][3] = -6.06998e-05;
        emcdphi_mean_p0[7][0][0] = -0.000594594;
        emcdphi_mean_p0[7][0][1] = -0.00377673;
        emcdphi_mean_p0[7][0][2] = -0.000462001;
        emcdphi_mean_p0[7][0][3] = 9.91074e-05;
        emcdphi_mean_p0[7][1][0] = 0.000916568;
        emcdphi_mean_p0[7][1][1] = 0.00461841;
        emcdphi_mean_p0[7][1][2] = 7.55823e-05;
        emcdphi_mean_p0[7][1][3] = -3.06493e-05;
        emcdphi_mean_p1[0][0][0] = 5.54239e-06;
        emcdphi_mean_p1[0][0][1] = 7.14563e-06;
        emcdphi_mean_p1[0][0][2] = -3.23437e-06;
        emcdphi_mean_p1[0][0][3] = 4.53358e-07;
        emcdphi_mean_p1[0][1][0] = 1.58117e-05;
        emcdphi_mean_p1[0][1][1] = -9.65171e-06;
        emcdphi_mean_p1[0][1][2] = 3.55116e-06;
        emcdphi_mean_p1[0][1][3] = -6.0417e-07;
        emcdphi_mean_p1[1][0][0] = -3.48315e-06;
        emcdphi_mean_p1[1][0][1] = 7.68759e-06;
        emcdphi_mean_p1[1][0][2] = -4.00029e-06;
        emcdphi_mean_p1[1][0][3] = 5.98477e-07;
        emcdphi_mean_p1[1][1][0] = 9.17923e-06;
        emcdphi_mean_p1[1][1][1] = -1.93628e-05;
        emcdphi_mean_p1[1][1][2] = 8.56452e-06;
        emcdphi_mean_p1[1][1][3] = -1.24219e-06;
        emcdphi_mean_p1[2][0][0] = -9.4373e-06;
        emcdphi_mean_p1[2][0][1] = 3.63662e-06;
        emcdphi_mean_p1[2][0][2] = -1.5506e-06;
        emcdphi_mean_p1[2][0][3] = 3.52397e-07;
        emcdphi_mean_p1[2][1][0] = -6.24284e-06;
        emcdphi_mean_p1[2][1][1] = -4.92796e-06;
        emcdphi_mean_p1[2][1][2] = 3.06896e-06;
        emcdphi_mean_p1[2][1][3] = -6.18485e-07;
        emcdphi_mean_p1[3][0][0] = -2.47104e-05;
        emcdphi_mean_p1[3][0][1] = 1.62922e-05;
        emcdphi_mean_p1[3][0][2] = -7.06484e-06;
        emcdphi_mean_p1[3][0][3] = 1.01579e-06;
        emcdphi_mean_p1[3][1][0] = -1.59517e-05;
        emcdphi_mean_p1[3][1][1] = -3.54802e-06;
        emcdphi_mean_p1[3][1][2] = 3.4619e-06;
        emcdphi_mean_p1[3][1][3] = -8.3843e-07;
        emcdphi_mean_p1[4][0][0] = 5.88751e-06;
        emcdphi_mean_p1[4][0][1] = 9.60088e-06;
        emcdphi_mean_p1[4][0][2] = -5.1487e-06;
        emcdphi_mean_p1[4][0][3] = 9.41061e-07;
        emcdphi_mean_p1[4][1][0] = 9.71512e-06;
        emcdphi_mean_p1[4][1][1] = 1.07194e-07;
        emcdphi_mean_p1[4][1][2] = -1.1767e-06;
        emcdphi_mean_p1[4][1][3] = 1.05498e-07;
        emcdphi_mean_p1[5][0][0] = 4.81051e-06;
        emcdphi_mean_p1[5][0][1] = 4.14339e-06;
        emcdphi_mean_p1[5][0][2] = -1.48971e-06;
        emcdphi_mean_p1[5][0][3] = 3.98068e-07;
        emcdphi_mean_p1[5][1][0] = 8.16771e-06;
        emcdphi_mean_p1[5][1][1] = -5.454e-06;
        emcdphi_mean_p1[5][1][2] = 2.18862e-06;
        emcdphi_mean_p1[5][1][3] = -6.02582e-07;
        emcdphi_mean_p1[6][0][0] = 2.4967e-06;
        emcdphi_mean_p1[6][0][1] = 2.55108e-06;
        emcdphi_mean_p1[6][0][2] = -1.34781e-06;
        emcdphi_mean_p1[6][0][3] = 5.57236e-07;
        emcdphi_mean_p1[6][1][0] = 3.30007e-06;
        emcdphi_mean_p1[6][1][1] = -7.9956e-06;
        emcdphi_mean_p1[6][1][2] = 4.58552e-06;
        emcdphi_mean_p1[6][1][3] = -9.87046e-07;
        emcdphi_mean_p1[7][0][0] = -6.15291e-07;
        emcdphi_mean_p1[7][0][1] = 1.34262e-06;
        emcdphi_mean_p1[7][0][2] = -1.23626e-07;
        emcdphi_mean_p1[7][0][3] = 2.56736e-07;
        emcdphi_mean_p1[7][1][0] = -4.09347e-06;
        emcdphi_mean_p1[7][1][1] = 4.79749e-06;
        emcdphi_mean_p1[7][1][2] = -3.44609e-06;
        emcdphi_mean_p1[7][1][3] = 2.00389e-07;
        emcdphi_mean_p2[0][0][0] = 2.65004e-08;
        emcdphi_mean_p2[0][0][1] = 7.98793e-08;
        emcdphi_mean_p2[0][0][2] = 3.81498e-08;
        emcdphi_mean_p2[0][0][3] = 7.91258e-08;
        emcdphi_mean_p2[0][1][0] = 3.77595e-07;
        emcdphi_mean_p2[0][1][1] = -1.10058e-06;
        emcdphi_mean_p2[0][1][2] = 5.7214e-07;
        emcdphi_mean_p2[0][1][3] = -1.83597e-07;
        emcdphi_mean_p2[1][0][0] = 5.14685e-09;
        emcdphi_mean_p2[1][0][1] = 2.446e-08;
        emcdphi_mean_p2[1][0][2] = 7.83428e-08;
        emcdphi_mean_p2[1][0][3] = 7.18135e-08;
        emcdphi_mean_p2[1][1][0] = 8.63247e-08;
        emcdphi_mean_p2[1][1][1] = -5.22868e-07;
        emcdphi_mean_p2[1][1][2] = 1.84338e-07;
        emcdphi_mean_p2[1][1][3] = -1.09998e-07;
        emcdphi_mean_p2[2][0][0] = -2.16953e-07;
        emcdphi_mean_p2[2][0][1] = 4.68679e-07;
        emcdphi_mean_p2[2][0][2] = -1.95975e-07;
        emcdphi_mean_p2[2][0][3] = 1.22637e-07;
        emcdphi_mean_p2[2][1][0] = 1.72386e-07;
        emcdphi_mean_p2[2][1][1] = -7.69843e-07;
        emcdphi_mean_p2[2][1][2] = 3.24873e-07;
        emcdphi_mean_p2[2][1][3] = -1.33538e-07;
        emcdphi_mean_p2[3][0][0] = 2.11505e-07;
        emcdphi_mean_p2[3][0][1] = -4.57082e-07;
        emcdphi_mean_p2[3][0][2] = 4.29669e-07;
        emcdphi_mean_p2[3][0][3] = 2.00946e-08;
        emcdphi_mean_p2[3][1][0] = 6.58756e-08;
        emcdphi_mean_p2[3][1][1] = -5.00344e-07;
        emcdphi_mean_p2[3][1][2] = 1.70978e-07;
        emcdphi_mean_p2[3][1][3] = -1.08878e-07;
        emcdphi_mean_p2[4][0][0] = -1.471e-07;
        emcdphi_mean_p2[4][0][1] = 5.85772e-07;
        emcdphi_mean_p2[4][0][2] = -2.39857e-07;
        emcdphi_mean_p2[4][0][3] = 1.30601e-07;
        emcdphi_mean_p2[4][1][0] = -3.6168e-08;
        emcdphi_mean_p2[4][1][1] = 2.7529e-08;
        emcdphi_mean_p2[4][1][2] = -1.81154e-07;
        emcdphi_mean_p2[4][1][3] = -5.70187e-08;
        emcdphi_mean_p2[5][0][0] = -3.03911e-08;
        emcdphi_mean_p2[5][0][1] = 4.42149e-07;
        emcdphi_mean_p2[5][0][2] = -1.50328e-07;
        emcdphi_mean_p2[5][0][3] = 1.12467e-07;
        emcdphi_mean_p2[5][1][0] = 3.62007e-08;
        emcdphi_mean_p2[5][1][1] = -2.20748e-07;
        emcdphi_mean_p2[5][1][2] = 5.2236e-08;
        emcdphi_mean_p2[5][1][3] = -1.02994e-07;
        emcdphi_mean_p2[6][0][0] = -2.91429e-07;
        emcdphi_mean_p2[6][0][1] = 8.68503e-07;
        emcdphi_mean_p2[6][0][2] = -3.89512e-07;
        emcdphi_mean_p2[6][0][3] = 1.56176e-07;
        emcdphi_mean_p2[6][1][0] = 1.25336e-07;
        emcdphi_mean_p2[6][1][1] = -5.49247e-07;
        emcdphi_mean_p2[6][1][2] = 2.57225e-07;
        emcdphi_mean_p2[6][1][3] = -1.39778e-07;
        emcdphi_mean_p2[7][0][0] = -1.27253e-07;
        emcdphi_mean_p2[7][0][1] = 5.38526e-07;
        emcdphi_mean_p2[7][0][2] = -2.50184e-07;
        emcdphi_mean_p2[7][0][3] = 1.33996e-07;
        emcdphi_mean_p2[7][1][0] = 2.48218e-07;
        emcdphi_mean_p2[7][1][1] = -6.43813e-07;
        emcdphi_mean_p2[7][1][2] = 3.11875e-07;
        emcdphi_mean_p2[7][1][3] = -1.46756e-07;



        int ichargebin = 0;
        if (charge==1) ichargebin = 1;
        double p0 = emcdphi_mean_p0[sect][ichargebin][0]+emcdphi_mean_p0[sect][ichargebin][1]/pt+emcdphi_mean_p0[sect][ichargebin][2]/(pt*pt)+emcdphi_mean_p0[sect][ichargebin][3]/(pt*pt*pt);
        double p1 = emcdphi_mean_p1[sect][ichargebin][0]+emcdphi_mean_p1[sect][ichargebin][1]/pt+emcdphi_mean_p1[sect][ichargebin][2]/(pt*pt)+emcdphi_mean_p1[sect][ichargebin][3]/(pt*pt*pt);
        double p2 = emcdphi_mean_p2[sect][ichargebin][0]+emcdphi_mean_p2[sect][ichargebin][1]/pt+emcdphi_mean_p2[sect][ichargebin][2]/(pt*pt)+emcdphi_mean_p2[sect][ichargebin][3]/(pt*pt*pt);

        return p0+p1*zed+p2*zed*zed;

    }


    double Run12CuAuCut::get_emcdphi_sigma_data(int charge, int sect, double zed, double pt)
    { // should match the master recalibrator
      if (sect<0 || sect>7) return -9999;

      if (pt > 1.0) pt = 1.0;

        double emcdphi_sigma_p0[8][2][4] = {0};
        double emcdphi_sigma_p1[8][2][4] = {0};
        
        emcdphi_sigma_p0[0][0][0] = 0.00114283;
        emcdphi_sigma_p0[0][0][1] = 0.00160525;
        emcdphi_sigma_p0[0][0][2] = -0.000113565;
        emcdphi_sigma_p0[0][0][3] = 1.08878e-05;
        emcdphi_sigma_p0[0][1][0] = 0.00154701;
        emcdphi_sigma_p0[0][1][1] = 0.000846336;
        emcdphi_sigma_p0[0][1][2] = 0.000303504;
        emcdphi_sigma_p0[0][1][3] = -5.13679e-05;
        emcdphi_sigma_p0[1][0][0] = 0.000840784;
        emcdphi_sigma_p0[1][0][1] = 0.00230338;
        emcdphi_sigma_p0[1][0][2] = -0.00041066;
        emcdphi_sigma_p0[1][0][3] = 5.80679e-05;
        emcdphi_sigma_p0[1][1][0] = 0.00085573;
        emcdphi_sigma_p0[1][1][1] = 0.0022944;
        emcdphi_sigma_p0[1][1][2] = -0.000290693;
        emcdphi_sigma_p0[1][1][3] = 3.38684e-05;
        emcdphi_sigma_p0[2][0][0] = 0.00117318;
        emcdphi_sigma_p0[2][0][1] = 0.00138011;
        emcdphi_sigma_p0[2][0][2] = -9.55623e-05;
        emcdphi_sigma_p0[2][0][3] = 2.92599e-05;
        emcdphi_sigma_p0[2][1][0] = 0.00114897;
        emcdphi_sigma_p0[2][1][1] = 0.00128513;
        emcdphi_sigma_p0[2][1][2] = 7.17145e-05;
        emcdphi_sigma_p0[2][1][3] = -1.24231e-05;
        emcdphi_sigma_p0[3][0][0] = 0.00353648;
        emcdphi_sigma_p0[3][0][1] = -0.00301582;
        emcdphi_sigma_p0[3][0][2] = 0.00251046;
        emcdphi_sigma_p0[3][0][3] = -0.00037229;
        emcdphi_sigma_p0[3][1][0] = 0.0012656;
        emcdphi_sigma_p0[3][1][1] = 0.00140257;
        emcdphi_sigma_p0[3][1][2] = -0.000120608;
        emcdphi_sigma_p0[3][1][3] = 2.28301e-05;
        emcdphi_sigma_p0[4][0][0] = 0.00127132;
        emcdphi_sigma_p0[4][0][1] = 0.000784006;
        emcdphi_sigma_p0[4][0][2] = 0.000221461;
        emcdphi_sigma_p0[4][0][3] = -3.01196e-05;
        emcdphi_sigma_p0[4][1][0] = 0.00182344;
        emcdphi_sigma_p0[4][1][1] = -0.000683529;
        emcdphi_sigma_p0[4][1][2] = 0.00143823;
        emcdphi_sigma_p0[4][1][3] = -0.0002321;
        emcdphi_sigma_p0[5][0][0] = 0.000907632;
        emcdphi_sigma_p0[5][0][1] = 0.00135876;
        emcdphi_sigma_p0[5][0][2] = -3.47528e-05;
        emcdphi_sigma_p0[5][0][3] = 4.84252e-06;
        emcdphi_sigma_p0[5][1][0] = 0.000814163;
        emcdphi_sigma_p0[5][1][1] = 0.00170608;
        emcdphi_sigma_p0[5][1][2] = -0.000283441;
        emcdphi_sigma_p0[5][1][3] = 5.51644e-05;
        emcdphi_sigma_p0[6][0][0] = 0.00118233;
        emcdphi_sigma_p0[6][0][1] = 0.00113055;
        emcdphi_sigma_p0[6][0][2] = 0.000102891;
        emcdphi_sigma_p0[6][0][3] = -5.89958e-06;
        emcdphi_sigma_p0[6][1][0] = 0.001372;
        emcdphi_sigma_p0[6][1][1] = 0.00108182;
        emcdphi_sigma_p0[6][1][2] = 0.00010689;
        emcdphi_sigma_p0[6][1][3] = -1.21482e-05;
        emcdphi_sigma_p0[7][0][0] = 0.00103786;
        emcdphi_sigma_p0[7][0][1] = 0.00122404;
        emcdphi_sigma_p0[7][0][2] = 0.000224548;
        emcdphi_sigma_p0[7][0][3] = -4.55955e-05;
        emcdphi_sigma_p0[7][1][0] = 0.00103642;
        emcdphi_sigma_p0[7][1][1] = 0.00141572;
        emcdphi_sigma_p0[7][1][2] = 2.95717e-07;
        emcdphi_sigma_p0[7][1][3] = -2.23426e-06;
        emcdphi_sigma_p1[0][0][0] = -1.49025e-07;
        emcdphi_sigma_p1[0][0][1] = 3.87107e-07;
        emcdphi_sigma_p1[0][0][2] = -2.74381e-07;
        emcdphi_sigma_p1[0][0][3] = 6.01295e-08;
        emcdphi_sigma_p1[0][1][0] = -2.49382e-07;
        emcdphi_sigma_p1[0][1][1] = 6.43951e-07;
        emcdphi_sigma_p1[0][1][2] = -4.24983e-07;
        emcdphi_sigma_p1[0][1][3] = 8.42225e-08;
        emcdphi_sigma_p1[1][0][0] = -1.14921e-07;
        emcdphi_sigma_p1[1][0][1] = 3.12736e-07;
        emcdphi_sigma_p1[1][0][2] = -2.49383e-07;
        emcdphi_sigma_p1[1][0][3] = 5.70989e-08;
        emcdphi_sigma_p1[1][1][0] = -1.38414e-07;
        emcdphi_sigma_p1[1][1][1] = 3.17832e-07;
        emcdphi_sigma_p1[1][1][2] = -2.26344e-07;
        emcdphi_sigma_p1[1][1][3] = 5.13383e-08;
        emcdphi_sigma_p1[2][0][0] = -1.97698e-07;
        emcdphi_sigma_p1[2][0][1] = 4.27264e-07;
        emcdphi_sigma_p1[2][0][2] = -2.90732e-07;
        emcdphi_sigma_p1[2][0][3] = 6.33217e-08;
        emcdphi_sigma_p1[2][1][0] = -2.0107e-07;
        emcdphi_sigma_p1[2][1][1] = 4.36857e-07;
        emcdphi_sigma_p1[2][1][2] = -2.90085e-07;
        emcdphi_sigma_p1[2][1][3] = 6.22003e-08;
        emcdphi_sigma_p1[3][0][0] = -5.25548e-07;
        emcdphi_sigma_p1[3][0][1] = 1.10783e-06;
        emcdphi_sigma_p1[3][0][2] = -6.84399e-07;
        emcdphi_sigma_p1[3][0][3] = 1.1858e-07;
        emcdphi_sigma_p1[3][1][0] = -1.77722e-07;
        emcdphi_sigma_p1[3][1][1] = 4.07385e-07;
        emcdphi_sigma_p1[3][1][2] = -2.80472e-07;
        emcdphi_sigma_p1[3][1][3] = 6.07238e-08;
        emcdphi_sigma_p1[4][0][0] = -1.91441e-07;
        emcdphi_sigma_p1[4][0][1] = 4.17736e-07;
        emcdphi_sigma_p1[4][0][2] = -2.99128e-07;
        emcdphi_sigma_p1[4][0][3] = 6.67829e-08;
        emcdphi_sigma_p1[4][1][0] = -2.04076e-07;
        emcdphi_sigma_p1[4][1][1] = 4.85431e-07;
        emcdphi_sigma_p1[4][1][2] = -3.65718e-07;
        emcdphi_sigma_p1[4][1][3] = 7.4349e-08;
        emcdphi_sigma_p1[5][0][0] = -1.4236e-07;
        emcdphi_sigma_p1[5][0][1] = 3.33509e-07;
        emcdphi_sigma_p1[5][0][2] = -2.48843e-07;
        emcdphi_sigma_p1[5][0][3] = 5.84881e-08;
        emcdphi_sigma_p1[5][1][0] = -9.99829e-08;
        emcdphi_sigma_p1[5][1][1] = 2.11124e-07;
        emcdphi_sigma_p1[5][1][2] = -1.67102e-07;
        emcdphi_sigma_p1[5][1][3] = 4.3882e-08;
        emcdphi_sigma_p1[6][0][0] = -1.78686e-07;
        emcdphi_sigma_p1[6][0][1] = 4.37869e-07;
        emcdphi_sigma_p1[6][0][2] = -3.16325e-07;
        emcdphi_sigma_p1[6][0][3] = 6.87607e-08;
        emcdphi_sigma_p1[6][1][0] = -3.54932e-07;
        emcdphi_sigma_p1[6][1][1] = 7.48521e-07;
        emcdphi_sigma_p1[6][1][2] = -4.69366e-07;
        emcdphi_sigma_p1[6][1][3] = 9.11372e-08;
        emcdphi_sigma_p1[7][0][0] = -4.25718e-08;
        emcdphi_sigma_p1[7][0][1] = 1.45211e-07;
        emcdphi_sigma_p1[7][0][2] = -1.62174e-07;
        emcdphi_sigma_p1[7][0][3] = 4.36762e-08;
        emcdphi_sigma_p1[7][1][0] = -2.10977e-07;
        emcdphi_sigma_p1[7][1][1] = 4.70731e-07;
        emcdphi_sigma_p1[7][1][2] = -3.25347e-07;
        emcdphi_sigma_p1[7][1][3] = 6.99048e-08;



        int ichargebin = 0;
        if (charge==1) ichargebin = 1;
        double p0 = emcdphi_sigma_p0[sect][ichargebin][0]+emcdphi_sigma_p0[sect][ichargebin][1]/pt+emcdphi_sigma_p0[sect][ichargebin][2]/(pt*pt)+emcdphi_sigma_p0[sect][ichargebin][3]/(pt*pt*pt);
        double p1 = emcdphi_sigma_p1[sect][ichargebin][0]+emcdphi_sigma_p1[sect][ichargebin][1]/pt+emcdphi_sigma_p1[sect][ichargebin][2]/(pt*pt)+emcdphi_sigma_p1[sect][ichargebin][3]/(pt*pt*pt);

        return p0+p1*zed*zed;
    }

    double Run12CuAuCut::get_emcdz_mean_data(int charge, int sect, double theta, double pt)
    { // should match the master recalibrator
        if (sect<0 || sect>7) return -9999;

        if (pt > 1.0) pt = 1.0;

        double emcdz_mean_p0[8][2][4] = {0};
        double emcdz_mean_p1[8][2][4] = {0};
        double emcdz_mean_p2[8][2][4] = {0};

        emcdz_mean_p0[0][0][0] = 1.42447;
        emcdz_mean_p0[0][0][1] = -0.035709;
        emcdz_mean_p0[0][0][2] = -0.0135738;
        emcdz_mean_p0[0][0][3] = 0.000615321;
        emcdz_mean_p0[0][1][0] = 1.50088;
        emcdz_mean_p0[0][1][1] = -0.0377567;
        emcdz_mean_p0[0][1][2] = 0.0388918;
        emcdz_mean_p0[0][1][3] = -0.00919035;
        emcdz_mean_p0[1][0][0] = 1.52219;
        emcdz_mean_p0[1][0][1] = -0.121688;
        emcdz_mean_p0[1][0][2] = 0.0393454;
        emcdz_mean_p0[1][0][3] = -0.00628791;
        emcdz_mean_p0[1][1][0] = 1.53486;
        emcdz_mean_p0[1][1][1] = -0.11682;
        emcdz_mean_p0[1][1][2] = 0.0615105;
        emcdz_mean_p0[1][1][3] = -0.00878269;
        emcdz_mean_p0[2][0][0] = 1.44827;
        emcdz_mean_p0[2][0][1] = -0.0766676;
        emcdz_mean_p0[2][0][2] = 0.0546671;
        emcdz_mean_p0[2][0][3] = -0.00849818;
        emcdz_mean_p0[2][1][0] = 1.3532;
        emcdz_mean_p0[2][1][1] = -0.0783167;
        emcdz_mean_p0[2][1][2] = 0.00205915;
        emcdz_mean_p0[2][1][3] = 0.0040949;
        emcdz_mean_p0[3][0][0] = 1.61313;
        emcdz_mean_p0[3][0][1] = 0.322147;
        emcdz_mean_p0[3][0][2] = -0.132511;
        emcdz_mean_p0[3][0][3] = 0.0146203;
        emcdz_mean_p0[3][1][0] = 1.6985;
        emcdz_mean_p0[3][1][1] = -0.183749;
        emcdz_mean_p0[3][1][2] = 0.0443401;
        emcdz_mean_p0[3][1][3] = -0.0078308;
        emcdz_mean_p0[4][0][0] = 0.424444;
        emcdz_mean_p0[4][0][1] = 0.141647;
        emcdz_mean_p0[4][0][2] = -0.00669558;
        emcdz_mean_p0[4][0][3] = -0.0106954;
        emcdz_mean_p0[4][1][0] = 0.426736;
        emcdz_mean_p0[4][1][1] = -0.0661057;
        emcdz_mean_p0[4][1][2] = -0.0405006;
        emcdz_mean_p0[4][1][3] = 0.00144401;
        emcdz_mean_p0[5][0][0] = -0.00451071;
        emcdz_mean_p0[5][0][1] = -0.0371065;
        emcdz_mean_p0[5][0][2] = 0.0111776;
        emcdz_mean_p0[5][0][3] = -0.00580212;
        emcdz_mean_p0[5][1][0] = -0.0389088;
        emcdz_mean_p0[5][1][1] = -0.0343759;
        emcdz_mean_p0[5][1][2] = -0.0337094;
        emcdz_mean_p0[5][1][3] = 0.00114451;
        emcdz_mean_p0[6][0][0] = 0.201878;
        emcdz_mean_p0[6][0][1] = -0.0345497;
        emcdz_mean_p0[6][0][2] = -0.02952;
        emcdz_mean_p0[6][0][3] = -0.000261323;
        emcdz_mean_p0[6][1][0] = 0.216417;
        emcdz_mean_p0[6][1][1] = -0.037503;
        emcdz_mean_p0[6][1][2] = -0.0452368;
        emcdz_mean_p0[6][1][3] = 0.000806289;
        emcdz_mean_p0[7][0][0] = -0.427411;
        emcdz_mean_p0[7][0][1] = -0.166454;
        emcdz_mean_p0[7][0][2] = 0.00370701;
        emcdz_mean_p0[7][0][3] = -0.000592506;
        emcdz_mean_p0[7][1][0] = -0.441145;
        emcdz_mean_p0[7][1][1] = 0.00481069;
        emcdz_mean_p0[7][1][2] = -0.00599066;
        emcdz_mean_p0[7][1][3] = -0.00580242;
        emcdz_mean_p1[0][0][0] = -0.226288;
        emcdz_mean_p1[0][0][1] = -0.129178;
        emcdz_mean_p1[0][0][2] = 0.981069;
        emcdz_mean_p1[0][0][3] = -0.188633;
        emcdz_mean_p1[0][1][0] = -0.114269;
        emcdz_mean_p1[0][1][1] = 0.993975;
        emcdz_mean_p1[0][1][2] = 0.855991;
        emcdz_mean_p1[0][1][3] = -0.139805;
        emcdz_mean_p1[1][0][0] = 0.0974238;
        emcdz_mean_p1[1][0][1] = -0.515756;
        emcdz_mean_p1[1][0][2] = 1.08375;
        emcdz_mean_p1[1][0][3] = -0.199516;
        emcdz_mean_p1[1][1][0] = 0.502576;
        emcdz_mean_p1[1][1][1] = -0.280037;
        emcdz_mean_p1[1][1][2] = 1.21142;
        emcdz_mean_p1[1][1][3] = -0.197595;
        emcdz_mean_p1[2][0][0] = -1.09601;
        emcdz_mean_p1[2][0][1] = -0.248311;
        emcdz_mean_p1[2][0][2] = 0.846581;
        emcdz_mean_p1[2][0][3] = -0.134285;
        emcdz_mean_p1[2][1][0] = -1.17885;
        emcdz_mean_p1[2][1][1] = 0.248186;
        emcdz_mean_p1[2][1][2] = 1.22515;
        emcdz_mean_p1[2][1][3] = -0.221716;
        emcdz_mean_p1[3][0][0] = -1.26499;
        emcdz_mean_p1[3][0][1] = -3.30944;
        emcdz_mean_p1[3][0][2] = 2.97042;
        emcdz_mean_p1[3][0][3] = -0.464669;
        emcdz_mean_p1[3][1][0] = -2.0561;
        emcdz_mean_p1[3][1][1] = -0.684816;
        emcdz_mean_p1[3][1][2] = 1.63065;
        emcdz_mean_p1[3][1][3] = -0.274326;
        emcdz_mean_p1[4][0][0] = -2.08245;
        emcdz_mean_p1[4][0][1] = -1.57578;
        emcdz_mean_p1[4][0][2] = 2.15773;
        emcdz_mean_p1[4][0][3] = -0.36415;
        emcdz_mean_p1[4][1][0] = -1.56876;
        emcdz_mean_p1[4][1][1] = -3.56777;
        emcdz_mean_p1[4][1][2] = 3.45302;
        emcdz_mean_p1[4][1][3] = -0.540808;
        emcdz_mean_p1[5][0][0] = -1.45615;
        emcdz_mean_p1[5][0][1] = -1.20628;
        emcdz_mean_p1[5][0][2] = 1.97432;
        emcdz_mean_p1[5][0][3] = -0.326104;
        emcdz_mean_p1[5][1][0] = -2.09543;
        emcdz_mean_p1[5][1][1] = -0.509346;
        emcdz_mean_p1[5][1][2] = 1.18293;
        emcdz_mean_p1[5][1][3] = -0.177558;
        emcdz_mean_p1[6][0][0] = 3.88324;
        emcdz_mean_p1[6][0][1] = -0.0282532;
        emcdz_mean_p1[6][0][2] = 1.81489;
        emcdz_mean_p1[6][0][3] = -0.275073;
        emcdz_mean_p1[6][1][0] = 3.8999;
        emcdz_mean_p1[6][1][1] = -1.2715;
        emcdz_mean_p1[6][1][2] = 2.15387;
        emcdz_mean_p1[6][1][3] = -0.344388;
        emcdz_mean_p1[7][0][0] = 1.3204;
        emcdz_mean_p1[7][0][1] = 3.02369;
        emcdz_mean_p1[7][0][2] = 0.420337;
        emcdz_mean_p1[7][0][3] = -0.0542108;
        emcdz_mean_p1[7][1][0] = 1.92891;
        emcdz_mean_p1[7][1][1] = -0.0174463;
        emcdz_mean_p1[7][1][2] = 1.53396;
        emcdz_mean_p1[7][1][3] = -0.265839;
        emcdz_mean_p2[0][0][0] = -10.8632;
        emcdz_mean_p2[0][0][1] = 16.8366;
        emcdz_mean_p2[0][0][2] = -10.3731;
        emcdz_mean_p2[0][0][3] = 0.623398;
        emcdz_mean_p2[0][1][0] = -8.58188;
        emcdz_mean_p2[0][1][1] = 5.68236;
        emcdz_mean_p2[0][1][2] = -4.74283;
        emcdz_mean_p2[0][1][3] = -0.0750753;
        emcdz_mean_p2[1][0][0] = -12.9774;
        emcdz_mean_p2[1][0][1] = 26.4686;
        emcdz_mean_p2[1][0][2] = -13.0543;
        emcdz_mean_p2[1][0][3] = 0.725177;
        emcdz_mean_p2[1][1][0] = -17.6846;
        emcdz_mean_p2[1][1][1] = 36.8648;
        emcdz_mean_p2[1][1][2] = -19.4442;
        emcdz_mean_p2[1][1][3] = 1.79011;
        emcdz_mean_p2[2][0][0] = -19.1637;
        emcdz_mean_p2[2][0][1] = 33.0103;
        emcdz_mean_p2[2][0][2] = -18.4773;
        emcdz_mean_p2[2][0][3] = 1.78585;
        emcdz_mean_p2[2][1][0] = -18.7797;
        emcdz_mean_p2[2][1][1] = 32.5109;
        emcdz_mean_p2[2][1][2] = -17.531;
        emcdz_mean_p2[2][1][3] = 1.56789;
        emcdz_mean_p2[3][0][0] = -9.2741;
        emcdz_mean_p2[3][0][1] = 14.024;
        emcdz_mean_p2[3][0][2] = -6.00993;
        emcdz_mean_p2[3][0][3] = -0.0895611;
        emcdz_mean_p2[3][1][0] = -16.4318;
        emcdz_mean_p2[3][1][1] = 32.9804;
        emcdz_mean_p2[3][1][2] = -17.3271;
        emcdz_mean_p2[3][1][3] = 1.51894;
        emcdz_mean_p2[4][0][0] = -20.3999;
        emcdz_mean_p2[4][0][1] = 42.4433;
        emcdz_mean_p2[4][0][2] = -23.7404;
        emcdz_mean_p2[4][0][3] = 2.61723;
        emcdz_mean_p2[4][1][0] = -14.7925;
        emcdz_mean_p2[4][1][1] = 30.1331;
        emcdz_mean_p2[4][1][2] = -17.6523;
        emcdz_mean_p2[4][1][3] = 1.88063;
        emcdz_mean_p2[5][0][0] = -22.7225;
        emcdz_mean_p2[5][0][1] = 43.2567;
        emcdz_mean_p2[5][0][2] = -23.2062;
        emcdz_mean_p2[5][0][3] = 2.53867;
        emcdz_mean_p2[5][1][0] = -25.3783;
        emcdz_mean_p2[5][1][1] = 47.4878;
        emcdz_mean_p2[5][1][2] = -25.6614;
        emcdz_mean_p2[5][1][3] = 2.84735;
        emcdz_mean_p2[6][0][0] = -16.82;
        emcdz_mean_p2[6][0][1] = 33.4346;
        emcdz_mean_p2[6][0][2] = -20.0721;
        emcdz_mean_p2[6][0][3] = 2.16269;
        emcdz_mean_p2[6][1][0] = -16.9565;
        emcdz_mean_p2[6][1][1] = 33.3242;
        emcdz_mean_p2[6][1][2] = -19.6;
        emcdz_mean_p2[6][1][3] = 1.99418;
        emcdz_mean_p2[7][0][0] = -4.3749;
        emcdz_mean_p2[7][0][1] = 8.23346;
        emcdz_mean_p2[7][0][2] = -7.98903;
        emcdz_mean_p2[7][0][3] = 0.669682;
        emcdz_mean_p2[7][1][0] = -4.66473;
        emcdz_mean_p2[7][1][1] = 13.8939;
        emcdz_mean_p2[7][1][2] = -9.23589;
        emcdz_mean_p2[7][1][3] = 0.577274;


        int ichargebin = 0;
        if (charge==1) ichargebin = 1;
        double p0 = emcdz_mean_p0[sect][ichargebin][0]+emcdz_mean_p0[sect][ichargebin][1]/pt+emcdz_mean_p0[sect][ichargebin][2]/(pt*pt)+emcdz_mean_p0[sect][ichargebin][3]/(pt*pt*pt);
        double p1 = emcdz_mean_p1[sect][ichargebin][0]+emcdz_mean_p1[sect][ichargebin][1]/pt+emcdz_mean_p1[sect][ichargebin][2]/(pt*pt)+emcdz_mean_p1[sect][ichargebin][3]/(pt*pt*pt);
        double p2 = emcdz_mean_p2[sect][ichargebin][0]+emcdz_mean_p2[sect][ichargebin][1]/pt+emcdz_mean_p2[sect][ichargebin][2]/(pt*pt)+emcdz_mean_p2[sect][ichargebin][3]/(pt*pt*pt);

        return p0+p1*(theta-TMath::Pi()/2)+p2*(theta-TMath::Pi()/2)*(theta-TMath::Pi()/2)*(theta-TMath::Pi()/2);
    }

    double Run12CuAuCut::get_emcdz_sigma_data(int charge, int sect, double theta, double pt)
    { // should match the master recalibrator
        if (sect<0 || sect>7) return -9999;

        if (pt > 1.0) pt = 1.0;

        double emcdz_sigma_p0[8][2][4] = {0};
        double emcdz_sigma_p1[8][2][4] = {0};
        double emcdz_sigma_p2[8][2][4] = {0};

        emcdz_sigma_p0[0][0][0] = 0.730435;
        emcdz_sigma_p0[0][0][1] = 0.632495;
        emcdz_sigma_p0[0][0][2] = -0.0150206;
        emcdz_sigma_p0[0][0][3] = 0.00616103;
        emcdz_sigma_p0[0][1][0] = 0.752303;
        emcdz_sigma_p0[0][1][1] = 0.585132;
        emcdz_sigma_p0[0][1][2] = 0.0293188;
        emcdz_sigma_p0[0][1][3] = 0.000892143;
        emcdz_sigma_p0[1][0][0] = 0.569777;
        emcdz_sigma_p0[1][0][1] = 1.08212;
        emcdz_sigma_p0[1][0][2] = -0.18515;
        emcdz_sigma_p0[1][0][3] = 0.0298967;
        emcdz_sigma_p0[1][1][0] = 0.63788;
        emcdz_sigma_p0[1][1][1] = 0.903519;
        emcdz_sigma_p0[1][1][2] = -0.0519136;
        emcdz_sigma_p0[1][1][3] = 0.00848732;
        emcdz_sigma_p0[2][0][0] = 0.540703;
        emcdz_sigma_p0[2][0][1] = 1.0561;
        emcdz_sigma_p0[2][0][2] = -0.241606;
        emcdz_sigma_p0[2][0][3] = 0.048076;
        emcdz_sigma_p0[2][1][0] = 0.677463;
        emcdz_sigma_p0[2][1][1] = 0.78809;
        emcdz_sigma_p0[2][1][2] = -0.0324478;
        emcdz_sigma_p0[2][1][3] = 0.00420012;
        emcdz_sigma_p0[3][0][0] = 1.38609;
        emcdz_sigma_p0[3][0][1] = -0.912149;
        emcdz_sigma_p0[3][0][2] = 0.983017;
        emcdz_sigma_p0[3][0][3] = -0.144839;
        emcdz_sigma_p0[3][1][0] = 0.700235;
        emcdz_sigma_p0[3][1][1] = 0.700906;
        emcdz_sigma_p0[3][1][2] = -0.0325831;
        emcdz_sigma_p0[3][1][3] = 0.00793993;
        emcdz_sigma_p0[4][0][0] = 0.827836;
        emcdz_sigma_p0[4][0][1] = 0.489659;
        emcdz_sigma_p0[4][0][2] = 0.0528431;
        emcdz_sigma_p0[4][0][3] = -0.00570603;
        emcdz_sigma_p0[4][1][0] = 1.13332;
        emcdz_sigma_p0[4][1][1] = -0.28578;
        emcdz_sigma_p0[4][1][2] = 0.627944;
        emcdz_sigma_p0[4][1][3] = -0.0950635;
        emcdz_sigma_p0[5][0][0] = 0.705558;
        emcdz_sigma_p0[5][0][1] = 0.663369;
        emcdz_sigma_p0[5][0][2] = -0.0157565;
        emcdz_sigma_p0[5][0][3] = 0.00339608;
        emcdz_sigma_p0[5][1][0] = 0.624933;
        emcdz_sigma_p0[5][1][1] = 0.854459;
        emcdz_sigma_p0[5][1][2] = -0.144474;
        emcdz_sigma_p0[5][1][3] = 0.0298262;
        emcdz_sigma_p0[6][0][0] = 0.72615;
        emcdz_sigma_p0[6][0][1] = 0.768965;
        emcdz_sigma_p0[6][0][2] = -0.0258856;
        emcdz_sigma_p0[6][0][3] = 0.0089557;
        emcdz_sigma_p0[6][1][0] = 0.695889;
        emcdz_sigma_p0[6][1][1] = 0.754288;
        emcdz_sigma_p0[6][1][2] = -0.00424765;
        emcdz_sigma_p0[6][1][3] = 0.00344168;
        emcdz_sigma_p0[7][0][0] = 0.779413;
        emcdz_sigma_p0[7][0][1] = 0.665633;
        emcdz_sigma_p0[7][0][2] = 0.0550155;
        emcdz_sigma_p0[7][0][3] = -0.00578177;
        emcdz_sigma_p0[7][1][0] = 0.768119;
        emcdz_sigma_p0[7][1][1] = 0.647744;
        emcdz_sigma_p0[7][1][2] = 0.0474185;
        emcdz_sigma_p0[7][1][3] = -0.00442815;
        emcdz_sigma_p1[0][0][0] = 0.0197752;
        emcdz_sigma_p1[0][0][1] = -0.0242525;
        emcdz_sigma_p1[0][0][2] = -0.0171728;
        emcdz_sigma_p1[0][0][3] = 0.006136;
        emcdz_sigma_p1[0][1][0] = -0.123221;
        emcdz_sigma_p1[0][1][1] = 0.210552;
        emcdz_sigma_p1[0][1][2] = -0.0948874;
        emcdz_sigma_p1[0][1][3] = 0.00852123;
        emcdz_sigma_p1[1][0][0] = 0.0598096;
        emcdz_sigma_p1[1][0][1] = -0.12347;
        emcdz_sigma_p1[1][0][2] = 0.05451;
        emcdz_sigma_p1[1][0][3] = -0.00619139;
        emcdz_sigma_p1[1][1][0] = -0.161018;
        emcdz_sigma_p1[1][1][1] = 0.360778;
        emcdz_sigma_p1[1][1][2] = -0.171218;
        emcdz_sigma_p1[1][1][3] = 0.0205124;
        emcdz_sigma_p1[2][0][0] = 0.0624404;
        emcdz_sigma_p1[2][0][1] = -0.0479432;
        emcdz_sigma_p1[2][0][2] = -0.00531786;
        emcdz_sigma_p1[2][0][3] = 0.0068742;
        emcdz_sigma_p1[2][1][0] = -0.11703;
        emcdz_sigma_p1[2][1][1] = 0.191846;
        emcdz_sigma_p1[2][1][2] = -0.087644;
        emcdz_sigma_p1[2][1][3] = 0.0123161;
        emcdz_sigma_p1[3][0][0] = -0.293745;
        emcdz_sigma_p1[3][0][1] = 0.659736;
        emcdz_sigma_p1[3][0][2] = -0.359207;
        emcdz_sigma_p1[3][0][3] = 0.0516572;
        emcdz_sigma_p1[3][1][0] = 0.00492416;
        emcdz_sigma_p1[3][1][1] = 0.0719216;
        emcdz_sigma_p1[3][1][2] = -0.0506021;
        emcdz_sigma_p1[3][1][3] = 0.00903725;
        emcdz_sigma_p1[4][0][0] = -0.168205;
        emcdz_sigma_p1[4][0][1] = 0.370441;
        emcdz_sigma_p1[4][0][2] = -0.223053;
        emcdz_sigma_p1[4][0][3] = 0.0338106;
        emcdz_sigma_p1[4][1][0] = 0.581294;
        emcdz_sigma_p1[4][1][1] = -1.23186;
        emcdz_sigma_p1[4][1][2] = 0.690398;
        emcdz_sigma_p1[4][1][3] = -0.0985986;
        emcdz_sigma_p1[5][0][0] = 0.02285;
        emcdz_sigma_p1[5][0][1] = -0.0718208;
        emcdz_sigma_p1[5][0][2] = 0.0596208;
        emcdz_sigma_p1[5][0][3] = -0.00968948;
        emcdz_sigma_p1[5][1][0] = -0.0405862;
        emcdz_sigma_p1[5][1][1] = 0.146103;
        emcdz_sigma_p1[5][1][2] = -0.0890759;
        emcdz_sigma_p1[5][1][3] = 0.0164075;
        emcdz_sigma_p1[6][0][0] = 0.196824;
        emcdz_sigma_p1[6][0][1] = -0.234625;
        emcdz_sigma_p1[6][0][2] = 0.108481;
        emcdz_sigma_p1[6][0][3] = -0.0138209;
        emcdz_sigma_p1[6][1][0] = 0.0606957;
        emcdz_sigma_p1[6][1][1] = -0.0392414;
        emcdz_sigma_p1[6][1][2] = 0.0312869;
        emcdz_sigma_p1[6][1][3] = -0.00481017;
        emcdz_sigma_p1[7][0][0] = 0.0806406;
        emcdz_sigma_p1[7][0][1] = 0.0801081;
        emcdz_sigma_p1[7][0][2] = -0.0532768;
        emcdz_sigma_p1[7][0][3] = 0.00780852;
        emcdz_sigma_p1[7][1][0] = 0.135924;
        emcdz_sigma_p1[7][1][1] = 0.048101;
        emcdz_sigma_p1[7][1][2] = -0.0410871;
        emcdz_sigma_p1[7][1][3] = 0.00706196;
        emcdz_sigma_p2[0][0][0] = 2.47129;
        emcdz_sigma_p2[0][0][1] = -3.01719;
        emcdz_sigma_p2[0][0][2] = 1.64883;
        emcdz_sigma_p2[0][0][3] = -0.235824;
        emcdz_sigma_p2[0][1][0] = 2.23728;
        emcdz_sigma_p2[0][1][1] = -2.00578;
        emcdz_sigma_p2[0][1][2] = 0.729636;
        emcdz_sigma_p2[0][1][3] = -0.00704664;
        emcdz_sigma_p2[1][0][0] = 3.36467;
        emcdz_sigma_p2[1][0][1] = -3.72015;
        emcdz_sigma_p2[1][0][2] = 1.81851;
        emcdz_sigma_p2[1][0][3] = -0.270626;
        emcdz_sigma_p2[1][1][0] = 2.41653;
        emcdz_sigma_p2[1][1][1] = -2.14326;
        emcdz_sigma_p2[1][1][2] = 1.0456;
        emcdz_sigma_p2[1][1][3] = -0.142148;
        emcdz_sigma_p2[2][0][0] = 1.19831;
        emcdz_sigma_p2[2][0][1] = -0.02898;
        emcdz_sigma_p2[2][0][2] = -0.142642;
        emcdz_sigma_p2[2][0][3] = 0.0611923;
        emcdz_sigma_p2[2][1][0] = 1.65205;
        emcdz_sigma_p2[2][1][1] = -1.20354;
        emcdz_sigma_p2[2][1][2] = 0.602567;
        emcdz_sigma_p2[2][1][3] = -0.0878045;
        emcdz_sigma_p2[3][0][0] = 4.22388;
        emcdz_sigma_p2[3][0][1] = -7.75211;
        emcdz_sigma_p2[3][0][2] = 5.72238;
        emcdz_sigma_p2[3][0][3] = -0.940492;
        emcdz_sigma_p2[3][1][0] = 2.59808;
        emcdz_sigma_p2[3][1][1] = -1.57898;
        emcdz_sigma_p2[3][1][2] = 0.432846;
        emcdz_sigma_p2[3][1][3] = -0.0364169;
        emcdz_sigma_p2[4][0][0] = 2.05976;
        emcdz_sigma_p2[4][0][1] = -1.56749;
        emcdz_sigma_p2[4][0][2] = 0.582147;
        emcdz_sigma_p2[4][0][3] = -0.0475127;
        emcdz_sigma_p2[4][1][0] = 4.49809;
        emcdz_sigma_p2[4][1][1] = -8.67304;
        emcdz_sigma_p2[4][1][2] = 6.46021;
        emcdz_sigma_p2[4][1][3] = -1.0396;
        emcdz_sigma_p2[5][0][0] = 2.15332;
        emcdz_sigma_p2[5][0][1] = -1.82736;
        emcdz_sigma_p2[5][0][2] = 0.696843;
        emcdz_sigma_p2[5][0][3] = -0.0624063;
        emcdz_sigma_p2[5][1][0] = 0.113896;
        emcdz_sigma_p2[5][1][1] = 2.22349;
        emcdz_sigma_p2[5][1][2] = -1.68911;
        emcdz_sigma_p2[5][1][3] = 0.370271;
        emcdz_sigma_p2[6][0][0] = 3.18707;
        emcdz_sigma_p2[6][0][1] = -1.61468;
        emcdz_sigma_p2[6][0][2] = 0.30748;
        emcdz_sigma_p2[6][0][3] = 0.0208367;
        emcdz_sigma_p2[6][1][0] = 4.12434;
        emcdz_sigma_p2[6][1][1] = -3.23457;
        emcdz_sigma_p2[6][1][2] = 1.24697;
        emcdz_sigma_p2[6][1][3] = -0.147657;
        emcdz_sigma_p2[7][0][0] = 3.48237;
        emcdz_sigma_p2[7][0][1] = -2.37713;
        emcdz_sigma_p2[7][0][2] = 0.601384;
        emcdz_sigma_p2[7][0][3] = 0.0337993;
        emcdz_sigma_p2[7][1][0] = 3.72322;
        emcdz_sigma_p2[7][1][1] = -2.708;
        emcdz_sigma_p2[7][1][2] = 1.01371;
        emcdz_sigma_p2[7][1][3] = -0.140635;


        int ichargebin = 0;
        if (charge==1) ichargebin = 1;
        double p0 = emcdz_sigma_p0[sect][ichargebin][0]+emcdz_sigma_p0[sect][ichargebin][1]/pt+emcdz_sigma_p0[sect][ichargebin][2]/(pt*pt)+emcdz_sigma_p0[sect][ichargebin][3]/(pt*pt*pt);
        double p1 = emcdz_sigma_p1[sect][ichargebin][0]+emcdz_sigma_p1[sect][ichargebin][1]/pt+emcdz_sigma_p1[sect][ichargebin][2]/(pt*pt)+emcdz_sigma_p1[sect][ichargebin][3]/(pt*pt*pt);
        double p2 = emcdz_sigma_p2[sect][ichargebin][0]+emcdz_sigma_p2[sect][ichargebin][1]/pt+emcdz_sigma_p2[sect][ichargebin][2]/(pt*pt)+emcdz_sigma_p2[sect][ichargebin][3]/(pt*pt*pt);

        return p0+p1*(theta-TMath::Pi()/2)+p2*(theta-TMath::Pi()/2)*(theta-TMath::Pi()/2);
    }

    double Run12CuAuCut::get_emcdphi_mean_sim(int charge, int sect, double zed, double pt)
    { // should match the master recalibrator
      if (sect<0 || sect>7) return -9999;

      if (pt > 1.0) pt = 1.0;

        double emcdphi_mean_p0[8][2][4] = {0};
        double emcdphi_mean_p1[8][2][4] = {0};
        double emcdphi_mean_p2[8][2][4] = {0};

        int ichargebin = 0;
        if (charge==1) ichargebin = 1;
        double p0 = emcdphi_mean_p0[sect][ichargebin][0]+emcdphi_mean_p0[sect][ichargebin][1]/pt+emcdphi_mean_p0[sect][ichargebin][2]/(pt*pt)+emcdphi_mean_p0[sect][ichargebin][3]/(pt*pt*pt);
        double p1 = emcdphi_mean_p1[sect][ichargebin][0]+emcdphi_mean_p1[sect][ichargebin][1]/pt+emcdphi_mean_p1[sect][ichargebin][2]/(pt*pt)+emcdphi_mean_p1[sect][ichargebin][3]/(pt*pt*pt);
        double p2 = emcdphi_mean_p2[sect][ichargebin][0]+emcdphi_mean_p2[sect][ichargebin][1]/pt+emcdphi_mean_p2[sect][ichargebin][2]/(pt*pt)+emcdphi_mean_p2[sect][ichargebin][3]/(pt*pt*pt);

        return p0+p1*zed+p2*zed*zed;

    }


    double Run12CuAuCut::get_emcdphi_sigma_sim(int charge, int sect, double zed, double pt)
    { // should match the master recalibrator
      if (sect<0 || sect>7) return -9999;

      if (pt > 1.0) pt = 1.0;

        double emcdphi_sigma_p0[8][2][4] = {0};
        double emcdphi_sigma_p1[8][2][4] = {0};
        
        

        int ichargebin = 0;
        if (charge==1) ichargebin = 1;
        double p0 = emcdphi_sigma_p0[sect][ichargebin][0]+emcdphi_sigma_p0[sect][ichargebin][1]/pt+emcdphi_sigma_p0[sect][ichargebin][2]/(pt*pt)+emcdphi_sigma_p0[sect][ichargebin][3]/(pt*pt*pt);
        double p1 = emcdphi_sigma_p1[sect][ichargebin][0]+emcdphi_sigma_p1[sect][ichargebin][1]/pt+emcdphi_sigma_p1[sect][ichargebin][2]/(pt*pt)+emcdphi_sigma_p1[sect][ichargebin][3]/(pt*pt*pt);

        return p0+p1*zed*zed;
    }

    double Run12CuAuCut::get_emcdz_mean_sim(int charge, int sect, double theta, double pt)
    { // should match the master recalibrator
        if (sect<0 || sect>7) return -9999;

        if (pt > 1.0) pt = 1.0;

        double emcdz_mean_p0[8][2][4] = {0};
        double emcdz_mean_p1[8][2][4] = {0};
        double emcdz_mean_p2[8][2][4] = {0};


        int ichargebin = 0;
        if (charge==1) ichargebin = 1;
        double p0 = emcdz_mean_p0[sect][ichargebin][0]+emcdz_mean_p0[sect][ichargebin][1]/pt+emcdz_mean_p0[sect][ichargebin][2]/(pt*pt)+emcdz_mean_p0[sect][ichargebin][3]/(pt*pt*pt);
        double p1 = emcdz_mean_p1[sect][ichargebin][0]+emcdz_mean_p1[sect][ichargebin][1]/pt+emcdz_mean_p1[sect][ichargebin][2]/(pt*pt)+emcdz_mean_p1[sect][ichargebin][3]/(pt*pt*pt);
        double p2 = emcdz_mean_p2[sect][ichargebin][0]+emcdz_mean_p2[sect][ichargebin][1]/pt+emcdz_mean_p2[sect][ichargebin][2]/(pt*pt)+emcdz_mean_p2[sect][ichargebin][3]/(pt*pt*pt);

        return p0+p1*(theta-TMath::Pi()/2)+p2*(theta-TMath::Pi()/2)*(theta-TMath::Pi()/2)*(theta-TMath::Pi()/2);
    }

    double Run12CuAuCut::get_emcdz_sigma_sim(int charge, int sect, double theta, double pt)
    { // should match the master recalibrator
        if (sect<0 || sect>7) return -9999;

        if (pt > 1.0) pt = 1.0;

        double emcdz_sigma_p0[8][2][4] = {0};
        double emcdz_sigma_p1[8][2][4] = {0};
        double emcdz_sigma_p2[8][2][4] = {0};

        int ichargebin = 0;
        if (charge==1) ichargebin = 1;
        double p0 = emcdz_sigma_p0[sect][ichargebin][0]+emcdz_sigma_p0[sect][ichargebin][1]/pt+emcdz_sigma_p0[sect][ichargebin][2]/(pt*pt)+emcdz_sigma_p0[sect][ichargebin][3]/(pt*pt*pt);
        double p1 = emcdz_sigma_p1[sect][ichargebin][0]+emcdz_sigma_p1[sect][ichargebin][1]/pt+emcdz_sigma_p1[sect][ichargebin][2]/(pt*pt)+emcdz_sigma_p1[sect][ichargebin][3]/(pt*pt*pt);
        double p2 = emcdz_sigma_p2[sect][ichargebin][0]+emcdz_sigma_p2[sect][ichargebin][1]/pt+emcdz_sigma_p2[sect][ichargebin][2]/(pt*pt)+emcdz_sigma_p2[sect][ichargebin][3]/(pt*pt*pt);

        return p0+p1*(theta-TMath::Pi()/2)+p2*(theta-TMath::Pi()/2)*(theta-TMath::Pi()/2);
    }

    bool Run12CuAuCut::applyEventCut(PHCompositeNode *topNode)
    {
      //===================================================================
      //                       BBCZ trigger selection
      //===================================================================  
      TrigLvl1* _Trig_ptr = findNode::getClass<TrigLvl1>(topNode, "TrigLvl1");
      if ( !_Trig_ptr )
      {
        std::cout << PHWHERE << "can't find TrigLvl1 Node" << std::endl;
        return 0; // exit(1);
      }
        
	  int trigscaled_on = _Trig_ptr->get_lvl1_trigscaled_bit(TRIGGERBIT);
      if ( !trigscaled_on ) return false;

      //ZDC conincidence                         
      PHGlobal* phg = findNode::getClass<PHGlobal>(topNode,"PHGlobal");
      if( !phg )
	  {
	    std::cout<<"can't find PHGlobal "<<std::endl;
        return false;                  
	  }
      //float zdc1 = phg->getZdcEnergyN();
      //float zdc2 = phg->getZdcEnergyS();
      //float zdcz = phg->getZdcZVertex();
      //bool isZDCOK = (zdc1>0 && zdc2>0 && zdcz > -9000);
      //if ( !isZDCOK ) return false;
      //return true;

	float cent = phg->getCentrality();
	//if(cent < 60 || cent > 93) return false;
	if(cent > 93) return false;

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

      if( ncluster == 0 ) return false;
      return true;
    }

	bool Run12CuAuCut::applySingleCut(PHCentralTrack* d_trk, int itrk)
	{
      
		recoConsts* rc =  recoConsts::instance();
        int mode = rc->get_IntFlag("RD_TO_MC");


        double px = d_trk->get_px(itrk);
        double py = d_trk->get_py(itrk);
        double pz = d_trk->get_pz(itrk);
        double ecore = d_trk->get_ecore(itrk);
        double p = sqrt( px*px + py*py + pz*pz );
        double pT = sqrt(px*px + py*py);
        int sect = -9999;
        d_trk->get_dcarm(itrk) == 0 ? sect = 7 - d_trk->get_sect(itrk) : sect = d_trk->get_sect(itrk);
        
        double dep = -9999;
        if(mode==0)  dep = (ecore/p - get_eoverp_mean(sect, pT))/get_eoverp_sigma(sect, pT); 
	    if(mode==1)  dep = (ecore/p - get_eoverp_mean_sim(sect, pT))/get_eoverp_sigma_sim(sect, pT);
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
        if ( EMCSDPHI>-99 && fabs(d_trk->get_emcsdphi_e(itrk))>=EMCSDPHI ) return false; 
        if ( EMCSDZ>-99 && fabs(d_trk->get_emcsdz_e(itrk))>=EMCSDZ ) return false; 
        
        if ( PROB>-99 && d_trk->get_prob(itrk)<=PROB ) return false;
        if ( EOVERP>-99 && ecore/p<=EOVERP ) return false;
        if ( DEP[0]>-99 && dep<=DEP[0] ) return false;
        if ( DEP[1]>-99 && dep>=DEP[1] ) return false;
        
        return true;
		
	}

    bool Run12CuAuCut::applyClusterCut(emcClusterContent* emc)
    {
      
        int sector = -9999;
        emc->arm() == 0 ? sector = emc->sector() : sector = 7 - emc->sector();
        int y = emc->iypos();
        int z = emc->izpos();
        
	if ( EMC_DEADMAP && EMCMAP[sector][y][z]) return false;
      
        if (emc->ecore() <= EMC_ECORE) return false;
        if (emc->chi2() >= EMC_CHI2) return false;
        
        return true;
    }

}
