#ifndef __RUN15CUT_noVTX_H__
#define __RUN15CUT_noVTX_H__

//////////////////////////////////////////////////////////////////////////
//                                                                      //
// Run15Cut_noVTX                                                             //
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

class TDirectory;
class PHCompositeNode;
class PHCentralTrack;
class emcClusterContent;
class recoConsts;

namespace DileptonAnalysis
{
    class MyTrack;
    class MyVTXTrack;
    class MyCluster;

    class Run15Cut_noVTX : public MyCut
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
        
        
    public:
        Run15Cut_noVTX()
        {

            E_PT           = 0.2; // 0.15 in RDanalyzer for simulation to study smearing effect
            QUALITY[0]     = 31;
            QUALITY[1]     = 51;
            QUALITY[2]     = 63;
            Z_GLOBAL       = 75;
            N0             = 0;
            DISP           = 5;
            CHI2_NPE0      = 10;
            EOVERP         = 0.4;
            DEP[0]         = -999;//-2; //can be applied offline
            DEP[1]         = -999;//5;
	        PROB           = 0.01;
            EMCDPHI        = 0.08; //0.05 ~5 sigma
            EMCDZ          = 25; //20 ~5 sigma
            EMCSDPHI       = -999;//8;//-999; 
            EMCSDZ         = -999;//8;//-999;
            
            EMC_CHI2       = 5;
            EMC_ECORE      = 0.30;
            EMC_STOCH2     = -999; // 1.4
            EMC_PROB       = -999;//0.01;
            
            std::cout<<"Run15Cut_noVTX loaded... "<<std::endl;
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
        
        virtual ~Run15Cut_noVTX() {  };
        
        void         Reset()
        {
            //Trigger: 3 - Central, 4 - BBCLL1(>1 tubes) narrowvtx, 5 - BBCLL1(>1 tubes), 6 - BBCLL1(>1 tubes) novertex
            E_PT           = 0.2; // 0.15 in RDanalyzer for simulation to study smearing effect
            QUALITY[0]     = 31;
            QUALITY[1]     = 51;
            QUALITY[2]     = 63;
            Z_GLOBAL       = 75;
            N0             = 0;
            DISP           = 5;
            CHI2_NPE0      = 10;
            EOVERP         = 0.4;
            DEP[0]         = -999;//-2; //can be applied offline
            DEP[1]         = -999;//5;
            PROB           = 0.01;
            EMCDPHI        = 0.08; //0.05 ~5 sigma
            EMCDZ          = 25; //20 ~5 sigma
            EMCSDPHI       = -999;//8;//-999; 
            EMCSDZ         = -999;//8;//-999;
            
            EMC_CHI2       = 5;
            EMC_ECORE      = 0.30;
            EMC_STOCH2     = -999; // 1.4
            EMC_PROB       = -999;//0.01;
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
        bool         applySingleCut(PHCentralTrack* d_trk, int itrk);  // electron/positron cut
        bool         applyClusterCut(emcClusterContent* emc);
        
        float        get_stoch2(float ecore, float ecent, float chi2);
        float        getPhiv(float px_e, float py_e, float pz_e, float px_p, float py_p, float pz_p);
        
        static double       get_eoverp_mean_pp200(int sect, double pT);
        static double       get_eoverp_sigma_pp200(int sect, double pT);

        static double       get_eoverp_mean_pAu200(int sect, double pT);
        static double       get_eoverp_sigma_pAu200(int sect, double pT);

        static double       get_eoverp_mean_sim(int sect, double pT);
        static double       get_eoverp_sigma_sim(int sect, double pT);

        static double       get_emcdphi_mean_data(int charge, int sect, double zed, double pt);
        static double       get_emcdphi_sigma_data(int charge, int sect, double zed, double pt);
        static double       get_emcdz_mean_data(int charge, int sect, double theta, double pt);
        static double       get_emcdz_sigma_data(int charge, int sect, double theta, double pt);

        static double       get_emcdphi_mean_sim(int charge, int sect, double zed, double pt);
        static double       get_emcdphi_sigma_sim(int charge, int sect, double zed, double pt);
        static double       get_emcdz_mean_sim(int charge, int sect, double theta, double pt);
        static double       get_emcdz_sigma_sim(int charge, int sect, double theta, double pt);
        
        ClassDef(Run15Cut_noVTX,1)  // A track segment
    };
}

#endif /*__RUN15CUT_noVTX_H__*/

