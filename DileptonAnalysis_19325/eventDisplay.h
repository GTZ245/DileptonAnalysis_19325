#ifndef __EVENTDISPLAY_H__
#define __EVENTDISPLAY_H__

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

class TFile;
class TTree;
class TH1F;
class TH2F;
class TH3F;
class THmulf;

class Fun4AllServer;
class recoConsts;

class PreviousEvent;
class PHCompositeNode;
class PHGlobal;
class TrigLvl1;
class PHCentralTrack;
class emcClusterContainer;
class emcClusterContent;
class RunHeader;
class BbcRaw;
class BbcCalib;
class VtxOut;
class ReactionPlaneObject;
class ReactionPlaneSngl;
class SvxSegmentList;
class SvxCentralTrackList;
class SvxClusterList;
class McEvalSingleList;

namespace DileptonAnalysis
{
    class MyEvent;
    class MyCut;

    class eventDisplay: public SubsysReco
    {
      public:
        eventDisplay(const char *outfile = "TEST.root");
        virtual ~eventDisplay();
        
        int   Init(PHCompositeNode *topNode);
        int   InitRun(PHCompositeNode *topNode);
        int   process_event(PHCompositeNode *topNode);
        int   ResetEvent(PHCompositeNode *topNode) {return 0;};
        int   Reset(PHCompositeNode *topNode) {return 0;};
        int   End(PHCompositeNode *topNode);
        int   GetNodes(PHCompositeNode *topNode);
        bool  trigger_selection();
        
        void  Print(const char *what) const {return;};
        
      protected:   
        TFile* f;
        recoConsts* rc; 
        Fun4AllServer* se;

        MyCut* cut;
        MyEvent event;

        PHGlobal* phg;
        TrigLvl1* _Trig_ptr;    
        PHCentralTrack* trk;
        emcClusterContainer* emccont;

        RunHeader* header;
        BbcRaw* bbcraw;
        BbcCalib* bbccalib;
        VtxOut* vtxout;
        ReactionPlaneObject* rp;
        ReactionPlaneSngl* rpsngl;

        PreviousEvent* d_peve;

        SvxSegmentList *svxseglist;
        SvxCentralTrackList* svxcentraltrackssngl;
        SvxClusterList *svxhitlist;

        McEvalSingleList* mctrk;
        
        int ncalls;
        int runno;
        int runselection;
        int systemselection;
        double bbczcut_val;
        int cent_cut;
        int mc_mode;
        
        int debug_mode;

        int counter;
        
        string OutFileName;

    };
}

#endif /* __eventDisplay_H__ */



