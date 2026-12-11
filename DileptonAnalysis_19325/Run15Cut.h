#ifndef __RUN15CUT_H__
#define __RUN15CUT_H__

//////////////////////////////////////////////////////////////////////////
//                                                                      //
// Run15Cut                                                             //
//                                                                      //
// Description of the cutting variables                                 //
//                                                                      //
//////////////////////////////////////////////////////////////////////////

#include <cstdio>
#include <iostream>
#include <fstream>
#include <TObject.h>
#include <TRefArray.h>
#include <TRef.h>
#include <TH1.h>
#include <TBits.h>
#include <TMath.h>
#include <TGraphErrors.h>
#include "SubsysReco.h"
#include "TOAD.h"
#include "MyCut.h"

const int narms = 2;
const int ncharge = 2;
const int rungroups = 10;
const int total_vtx_layers = 8;
const int nvtx_layers = 4;
const float step_size = 0.01;
const float pi = TMath::ACos(-1);

//-----Residual Rotations in the two arms-------//

const float res_rot_east = 0.001;
const float res_rot_west = -0.001;

//-------------------Run Group Division for Run 15-------------------//

const int dilep_run_lo[rungroups] = {421707, 423185, 425166, 427015, 429028, 430018, 430916, 431433, 432643, 435338}; 
const int dilep_run_hi[rungroups] = {423184, 425165, 427014, 429027, 430017, 430915, 431432, 432642, 435337, 436647}; 

//==========================================pp================================================ppAu=========pAu=======//


//-----Parameters for alpha correction for east and west arm---------// This is the pT correction parameters

const float dilep_xoffset_east[rungroups] = {-0.1206, -0.1911, -0.2404, -0.2125, -0.2621, -0.2544, -0.2544, -0.2677, -0.2238, -0.2763};
const float dilep_yoffset_east[rungroups] = {0.06981, 0.09054, 0.06935, 0.08891, 0.07455, 0.0835, 0.0835, 0.08246, 0.08964, 0.0947};
const float dilep_xoffset_west[rungroups] = {0.1557, 0.01626, 0.1468, 0.1415, 0.219, 0.1956, 0.1956, 0.1592, 0.03651, 0.661};
const float dilep_yoffset_west[rungroups] = {0.07093, 0.07841, 0.03483, 0.06117, 0.01006, 0.04768, 0.04768, 0.02727, 0.134, 0.1287};

//-----Parameter 0, 1 and 2 for east arm for both phi and theta -------// These are the parameters for geometrical misallignments

const float dilep_par0_phi_east[rungroups] = { -0.002737, -0.003160, -0.003163, -0.002977, -0.002770, -0.002941, -0.002984, -0.003338, -0.003371, -0.003401};
const float dilep_par1_phi_east[rungroups] = { -0.009406, -0.008442, -0.007662, -0.006851, -0.013297, -0.008606, -0.008568, -0.008171, -0.007136, -0.009747};
const float dilep_par2_phi_east[rungroups] = { -0.012714, -0.011828, -0.011076, -0.010584, -0.016394, -0.012127, -0.012042, -0.011757, -0.010718, -0.013077};

//-----Parameter 0, 1 and 2 for west arm for both phi and theta -------// These are the parameters for geometrical misallignments

const float dilep_par0_phi_west[rungroups] = { 0.001542, 0.000921, 0.001525, 0.001560, 0.002162, 0.001402, 0.001423, 0.001582, 0.001795, 0.004233};
const float dilep_par1_phi_west[rungroups] = { -0.003119, -0.001259, -0.004287, -0.003496, -0.003864, -0.003380, -0.003203, -0.004293, -0.001641, -0.003190};
const float dilep_par2_phi_west[rungroups] = { 0.007300, 0.005753, 0.008184, 0.007864, 0.008031, 0.007420, 0.007265, 0.008408, 0.005765, 0.007365};

class TDirectory;
class PHCompositeNode;
class PHCentralTrack;
class emcClusterContent;
class McEvalSingleList;
class recoConsts;

namespace DileptonAnalysis
{
    class MyTrack;
    class MyVTXTrack;
    class MyCluster;

    class Run15Cut : public MyCut
    {
    private:
        // event selection
        //int        TRIGGERBIT;
        
        // single cut
        int        QUALITY[3];
        float      Z_GLOBAL; // <|cut value|
        
        // eid cut
        float      E_PT;
        float      N0; // >cut value
        float      DISP; // <cut value
        float      CHI2_NPE0; //< cut value
        
        float      EOVERP;
        float      DEP[2];
        float      PROB; // >cut value
        float      EMCDPHI;
        float      EMCDZ;
        float      EMCSDPHI;
        float      EMCSDZ;
        
        // cluster cut
        float      EMC_CHI2; // <cut value
        float      EMC_ECORE; // >cut value
        float      EMC_STOCH2; // >cut value
        float      EMC_PROB;// < cut value

        // 0 = L1, 1 = L2 , 2 = L3, 3 = L4  --> nvtx_layers
        // 0 -ve charge, 1 +ve charge --> ncharge
        // 0 = east and 1 = west --> narms
        
        
    public:
        Run15Cut()
        {

            E_PT           = 0.4; // 0.15 in RDanalyzer for simulation to study smearing effect
            QUALITY[0]     = 31;
            QUALITY[1]     = 51;
            QUALITY[2]     = 63;
            Z_GLOBAL       = 75;
            N0             = 1;
            DISP           = 5;
            CHI2_NPE0      = 10;
            EOVERP         = 0.5;
            DEP[0]         = -999;//-2; //can be applied offline
            DEP[1]         = -999;//5;
	        PROB           = 0.01;
            EMCDPHI        = 0.05; // ~5 sigma
            EMCDZ          = 20; // ~5 sigma
            EMCSDPHI       = -999;//8;//-999; 
            EMCSDZ         = -999;//8;//-999;
            
            EMC_CHI2       = 5;
            EMC_ECORE      = 0.20;
            EMC_STOCH2     = -999; // 1.4
            EMC_PROB       = -999;//0.01;
            
            std::cout<<"Run15Cut loaded... "<<std::endl;
            std::cout<<"***Event selection*** "<<std::endl;
	    std::cout<<"No ZDC coincidence"<<std::endl;
            
            std::cout<<"***Single track selection***"<<std::endl;
            if (QUALITY[0]>-99) std::cout<<"quality = "<<QUALITY[0]<<std::endl;
            if (QUALITY[1]>-99) std::cout<<"quality = "<<QUALITY[1]<<std::endl;
            if (QUALITY[2]>-99) std::cout<<"quality = "<<QUALITY[2]<<std::endl;
            if (Z_GLOBAL>-99) std::cout<<"|z_global| < "<<Z_GLOBAL<<std::endl;
            
            std::cout<<"***e+/- track selection***"<<std::endl;
            if (E_PT>-99) std::cout<<"pT > "<<E_PT<<std::endl;
            if (N0>-99) std::cout<<"n0 >= "<<N0<<std::endl;
            if (DISP>-99) std::cout<<"disp < "<<DISP<<std::endl;
            if (CHI2_NPE0>-99) std::cout<<"chi2/npe0 < "<<CHI2_NPE0<<std::endl;
            if (EMCDPHI>-99) std::cout<<"emc matching cut in: emcdphi < "<<EMCDPHI<<"rad"<<std::endl;
            if (EMCDZ>-99) std::cout<<"emc matching cut in: emcdz < "<<EMCDZ<<"cm"<<std::endl;
            if (EMCSDPHI>-99) std::cout<<"emc matching cut (sigmalized) in: emcsdphi < "<<EMCSDPHI<<"sigma"<<std::endl;
            if (EMCSDZ>-99) std::cout<<"emc matching cut (sigmalized) in: emcsdz < "<<EMCSDZ<<"sigma"<<std::endl;
            if (PROB>-99) std::cout<<"prob > "<<PROB<<std::endl;
            if (EOVERP>-99) std::cout<<"E/p > "<<EOVERP<<std::endl;
            if (DEP[0]>-99) std::cout<<"dep > "<<DEP[0]<<std::endl;
            if (DEP[1]>-99) std::cout<<"dep < "<<DEP[1]<<std::endl;
            
            std::cout<<"***Cluster selection***"<<std::endl;
            if (EMC_CHI2>-99) std::cout<<"chi2 < "<<EMC_CHI2<<std::endl;
            if (EMC_ECORE>-99) std::cout<<"ecore > "<<EMC_ECORE<<std::endl;
            if (EMC_PROB>-99) std::cout<<"prob > "<<EMC_PROB<<std::endl; 
            
        };
        
        virtual ~Run15Cut() {  };
        
        void         Reset()
        {
            //Trigger: 3 - Central, 4 - BBCLL1(>1 tubes) narrowvtx, 5 - BBCLL1(>1 tubes), 6 - BBCLL1(>1 tubes) novertex
            E_PT           = 0.4; // 0.15 in RDanalyzer for simulation to study smearing effect
            QUALITY[0]     = 31;
            QUALITY[1]     = 51;
            QUALITY[2]     = 63;
            Z_GLOBAL       = 75;
            N0             = 1;
            DISP           = 5;
            CHI2_NPE0      = 10;
            EOVERP         = 0.5;
            DEP[0]         = -999; // -2, can be applied offline
            DEP[1]         = -999; // 5
            PROB           = 0.01;
            EMCDPHI        = 0.05; // ~5 sigma
            EMCDZ          = 20; // ~5 sigma
            EMCSDPHI       = -999;//8;//-999; // remove sigmalized cut for Run14AuAu because the recalibrator doesn't work for simulation
            EMCSDZ         = -999;//8;//-999;
            
            EMC_CHI2       = 5;
            EMC_ECORE      = 0.20;
            EMC_STOCH2     = -999; // 1.4
            EMC_PROB        =-999; // 0.01;
        };
        
        const int*   GetQualityCut() { return QUALITY; };
        float        GetZGlobalCut() { return Z_GLOBAL; };
        float        GetEPTCut() { return E_PT; };
        int          GetN0Cut() { return N0; };
        float        GetDispCut() { return DISP; };
        float        GetChi2Npe0Cut() { return CHI2_NPE0; };
        float        GetEoverPCut() { return EOVERP; };
        const float* GetDepCut() { return DEP; };
        float        GetProbCut() { return PROB; };
        float        GetEmcdphiCut() { return EMCDPHI; };
        float        GetEmcdzCut() { return EMCDZ; };
        float        GetEmcsdphiCut() { return EMCSDPHI; };
        float        GetEmcsdzCut() { return EMCSDZ; };
        float        GetEmcChi2Cut() { return EMC_CHI2; };
        float        GetEmcEcoreCut() { return EMC_ECORE; };
        float        GetEmcProbCut() { return EMC_PROB; };
        
        void         SetQualityCut(int* quality) { QUALITY[0] = quality[0]; QUALITY[1] = quality[1]; QUALITY[2] = quality[2]; }
        void         SetZGlobalCut(float z_global){ Z_GLOBAL = z_global; };
        void         SetEPTCut(float e_pt) { E_PT = e_pt; };
        void         SetN0Cut(int n0){ N0 = n0; };
        void         SetDispCut(float disp){ DISP = disp; };
        void         SetChi2Npe0Cut(float chi2_npe0){ CHI2_NPE0 = chi2_npe0; };
        void         SetEoverPCut(float eoverp){ EOVERP = eoverp; };
        void         SetDepCut(float* dep ){ DEP[0] = dep[0]; DEP[1] = dep[1]; };
        void         SetProbCut(float prob){ PROB = prob; };
        void         SetEmcdphiCut(float emcdphi) { EMCDPHI = emcdphi; };
        void         SetEmcdzCut(float emcdz) { EMCDZ = emcdz; };
        void         SetEmcsdphiCut(float emcsdphi) { EMCSDPHI = emcsdphi; };
        void         SetEmcsdzCut(float emcsdz) { EMCSDZ = emcsdz; };
        void         SetEmcChi2Cut(float emc_chi2){ EMC_CHI2 = emc_chi2; };
        void         SetEmcEcoreCut(float emc_ecore){ EMC_ECORE = emc_ecore; };
        void         SetEmcProbCut(float emc_prob){ EMC_PROB = emc_prob; };
        
        bool         applyEventCut(PHCompositeNode *topNode);
        bool         applySingleCutDilep(PHCompositeNode* topNode, PHCentralTrack* d_trk, int itrk);
	bool         applySingleCutDilepZeroField(PHCompositeNode* topNode, PHCentralTrack* d_trk, int itrk);
	bool         applyEventCutZeroField(PHCompositeNode* topNode);
        bool         applyClusterCut(emcClusterContent* emc);

        ClassDef(Run15Cut,1)  // A track segment
    };
}

#endif /*__RUN15CUT_H__*/

