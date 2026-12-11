#ifndef __TTreeMaker_H__
#define __TTreeMaker_H__

#include <deque>
#include <TFile.h>
#include <TTree.h>
#include <TH1.h>
#include <TH2.h>
#include <TH3.h>
#include "THmulf.h"
#include "SubsysReco.h"
#include "MyCut.h"

using namespace std;

const int NARMS = 2;
const int TOTAL_VTX_LAYERS = 8;
const int NSECT = 8;

class TFile;
class TVector3;
class TTree;
class TH1F;
class TH2F;
class TF1;
class Fun4AllServer;
class CentralityReco;
class recoConsts;

class PreviousEvent;
class PHCompositeNode;
class PHGlobal;
class TrigLvl1;
class PHCentralTrack;
class emcClusterContainer;
class emcClusterContent;
class ErtOut;
class RunHeader;
class BbcRaw;
class BbcCalib;
class BbcGeo;
class VtxOut;
class SvxClusterList;
class SvxSegmentList;
class SvxCentralTrackList;
class McEvalSingleList;
class emcGeaTrackContainer;
class emcGeaTrackContent;
class emcGeaClusterContainer;
class emcGeaClusterContent;
class emcGeaTowerContainer;
class emcGeaTowerContent;

namespace DileptonAnalysis
{
    class MyEvent;
    class MyCut;

    class TTreeMaker: public SubsysReco
    {
      public:
        TTreeMaker(const char *outfile = "TEST.root");
        virtual ~TTreeMaker();
        
        int   Init(PHCompositeNode *topNode);
        int   InitRun(PHCompositeNode *topNode);
        int   process_event(PHCompositeNode *topNode);
        int   ResetEvent(PHCompositeNode *topNode) {return 0;};
        int   Reset(PHCompositeNode *topNode) {return 0;};
        int   End(PHCompositeNode *topNode);

        int   GetNodes(PHCompositeNode *topNode);
        bool  trigger_selection();
        void  set_event(PHCompositeNode *topNode);
        
        void  fill_PHCentralTrks_to_myevent(PHCompositeNode *topNode);
        void  fill_SVXHits_to_myevent(PHCompositeNode *topNode);
        void  fill_SVXSegments_to_myevent(PHCompositeNode *topNode);
        void  fill_clusters_to_myevent(PHCompositeNode *topNode);
        void  fill_mctrks_to_myevent(PHCompositeNode *topNode);
        void  fill_mcclrs_to_myevent(PHCompositeNode *topNode);

        int   associate_McSingleTrack_to_PHCentralTrack(int _itrk_reco);
        
        emcGeaClusterContent*  associate_cluster_to_track(emcGeaTrackContent* _emctrk);
        emcGeaTowerContent*    associate_tower_to_track(emcGeaTrackContent* _emctrk);

        void  Print(const char *what) const {return;};
        
      protected:   
        TFile* f;
        TTree* T;
        recoConsts* rc; 
        Fun4AllServer* se;

        MyCut* cut;
        MyEvent event;

        PHGlobal* phg;
        TrigLvl1* _Trig_ptr;    
        PHCentralTrack* trk;
        emcClusterContainer* emccont;
        ErtOut* ertout;

        RunHeader* header;
        BbcRaw* bbcraw;
        BbcCalib* bbccalib;
        BbcGeo* bbcgeo;
        VtxOut* vtxout;

        PreviousEvent* d_peve;

        SvxClusterList *svxhitlist;
	SvxCentralTrackList *svxcentraltrackssngl;
	SvxSegmentList *svxseglist;
        McEvalSingleList* mctrk;
        emcGeaTrackContainer* emcgeatrk;
        emcGeaTrackContent* emctrk;
        emcGeaClusterContainer* emcgeaclus;
        emcGeaClusterContent* emcclus;
        emcGeaTowerContainer* emcgeatower;

        int ncalls;
        int runno;
        int runselection;
        int systemselection;
        double bbczcut_val;
        int cent_cut;
        int mc_mode;
        int debug_mode;
	int zero_field;
        int is_ert;
        
        int trk_fill;
        int clr_fill;
        int svxHits_fill;
        int svxsegments_fill;
        int mctrk_fill;
        int mcclr_fill;

	TProfile* hist[NSECT];

        double dilep_xoffset[NARMS];
        double dilep_yoffset[NARMS];
  
        double dilep_par0_phi[NARMS];
        double dilep_par1_phi[NARMS];
        double dilep_par2_phi[NARMS];

        string OutFileName;
    };
}

#endif /* __TTreeMaker_H__ */



