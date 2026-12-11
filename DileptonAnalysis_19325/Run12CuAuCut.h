#ifndef __Run12CUAUCUT_H__
#define __Run12CUAUCUT_H__

//////////////////////////////////////////////////////////////////////////
//                                                                      //
// Run12CuAuCut                                                             //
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
    
    class Run12CuAuCut : public MyCut
    {
    private:
        // event selection
        int        TRIGGERBIT;
        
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
        int        EMC_DEADMAP; // 0--w/o emc dead map, 1--w/ emc dead map
        float      EMC_STOCH2; // >cut value
        float      EMC_TOF;// < cut value
        
        // emc map
        int        EMCMAP[8][48][96];
        
    public:
        Run12CuAuCut()
        {

            E_PT           = 0.2; // 0.15 in RDanalyzer for simulation to study smearing effect
	        TRIGGERBIT     = 2;
	        QUALITY[0]     = 31;
            QUALITY[1]     = 51;
            QUALITY[2]     = 63;
            Z_GLOBAL       = 75;
            N0             = 1;
            DISP           = 5;
            CHI2_NPE0      = 10;
            EOVERP         = 0.5; //0.5
            DEP[0]         = -999; //-2; //can be applied offline
            DEP[1]         = -999; //5;
            PROB           = 0.01;
            EMCDPHI        = 0.05; // 0.05
            EMCDZ          = 20; // 20
            EMCSDPHI       = -999;//5; 
            EMCSDZ         = -999;//5;
            
            EMC_CHI2       = 3;
            EMC_ECORE      = 0.3;
            EMC_DEADMAP    = 1;
            EMC_STOCH2     = -999; // 1.4
            EMC_TOF        = -999; //5;
            
            std::cout<<"Run12CuAuCut loaded... "<<std::endl;
            std::cout<<"***Event selection*** "<<std::endl;
            std::cout<<"ZDC coincidence"<<std::endl;
            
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
            if (EMC_TOF>-99) std::cout<<"tof < "<<EMC_TOF<<std::endl;
            
            
            if (EMC_DEADMAP)
            {
                std::cout<<"emcal dead map in"<<std::endl;
                read_in_emcmap();
            }
            

            //std::cout<<"use rc_flag to turn on/off stoch2 cut"<<std::endl;
            //if (EMC_STOCH2>-99) std::cout<<"emc stoch2 < "<<EMC_STOCH2<<std::endl;
        };
        
        virtual ~Run12CuAuCut() {  };
        
        void         read_in_emcmap();
        void         Reset()
        {
            //Trigger: 3 - Central, 4 - BBCLL1(>1 tubes) narrowvtx, 5 - BBCLL1(>1 tubes), 6 - BBCLL1(>1 tubes) novertex
            E_PT           = 0.2; // 0.15 in RDanalyzer for simulation to study smearing effect
            TRIGGERBIT     = 2;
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
            EMCDPHI        = 0.05;// ~5 sigma
            EMCDZ          = 20;// ~5 sigma
            EMCSDPHI       = -999; //5; // remove sigmalized cut for Run14AuAu because the recalibrator doesn't work for simulation
            EMCSDZ         = -999; //5;
            
            EMC_CHI2       = 3;
            EMC_ECORE      = 0.3;
            EMC_DEADMAP    = 1;
            EMC_STOCH2     = -999; // 1.4
            EMC_TOF        = -999; //5;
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
        float        GetEmcTofCut() { return EMC_TOF; };
        int          GetEmcDeadMapStatus() { return EMC_DEADMAP; };
        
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
        void         SetEmcTofCut(float emc_tofcorr){ EMC_TOF = emc_tofcorr; };
        void         SetEmcDeadMapStatus(int emc_deadmap) { EMC_DEADMAP = emc_deadmap; };
        

        bool         applySingleCut(PHCentralTrack* d_trk, int itrk);  // electron/positron cut
        bool         applyClusterCut(emcClusterContent* emc);
        bool         applyEventCut(PHCompositeNode *topNode); 


        
        
        static double       get_eoverp_mean(int sect, double pT);
        static double       get_eoverp_sigma(int sect, double pT);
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
        

        ClassDef(Run12CuAuCut,1)  // A track segment
    };
}

#endif /*__Run12CuAuCut_H__*/

