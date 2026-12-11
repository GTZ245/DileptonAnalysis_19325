#ifndef __MYCUT_H__
#define __MYCUT_H__

//////////////////////////////////////////////////////////////////////////
//                                                                      //
// MyCut                                                                //
//                                                                      //
// Description of the cutting variables                                 //
//                                                                      //
//////////////////////////////////////////////////////////////////////////

#include <TObject.h>
#include <TRefArray.h>
#include <TRef.h>
#include <TH1.h>
#include <TBits.h>
#include <TMath.h>
#include "PHCompositeNode.h"
#include "PHIODataNode.h"
#include "PHCentralTrack.h"
#include "PHCentralTrackv24.h"
#include "emcClusterContainer.h"
#include "emcClusterContent.h"

#include "MyEvent.h"

class TDirectory;
class PHCompositeNode;
class PHCentralTrack;
class emcClusterContent;

namespace DileptonAnalysis
{
   class MyTrack;
   class MyCluster;

   class MyCut : public TObject
   {
   public:
      virtual ~MyCut() {  };

      virtual bool  applyEventCut(PHCompositeNode* topNode) { return 0; };
      virtual bool  applySingleCut(PHCentralTrack* d_trk, int itrk) { return 0; };
      virtual bool  applySingleCutDilep(PHCompositeNode* topNode, PHCentralTrack* d_trk, int itrk) { return 0; };
      virtual bool  applySingleCutDilepZeroField(PHCompositeNode* topNode, PHCentralTrack* d_trk, int itrk) { return 0; };
      virtual bool  applyEventCutZeroField(PHCompositeNode* topNode) { return 0; };
      virtual bool  applyClusterCut(emcClusterContent* emc) { return 0; };

      virtual void  Reset() {  };
      virtual void  Info() {  };

      virtual const int*   GetQualityCut() { return 0; };
      virtual float        GetZGlobalCut() { return 0; };
      virtual int          GetDCDeadMapStatus() { return 0; };
      virtual float        GetEPTCut() { return 0; };
      virtual int          GetN0Cut() { return 0; };
      virtual float        GetDispCut() { return 0; };
      virtual float        GetChi2Npe0Cut() { return 0; };
      virtual float        GetEoverPCut() { return 0; };
      virtual const float* GetDepCut() { return 0; };
      virtual float        GetProbCut() { return 0; };
      virtual float        GetEmcdphiCut() { return 0; };
      virtual float        GetEmcdzCut() { return 0; };
      virtual float        GetEmcsdphiCut() { return 0; };
      virtual float        GetEmcsdzCut() { return 0; };
      virtual float        GetRichGhostCut() { return 0; };
      virtual float        GetEmcChi2Cut() { return 0; };
      virtual float        GetEmcEcoreCut() { return 0; };
      virtual float        GetEmcProbCut() { return 0; };
      virtual int          GetEmcDeadMapStatus() { return 0; };

      virtual void         SetQualityCut(int* quality) {  };
      virtual void         SetZGlobalCut(float z_global) {  };
      virtual void         SetDCDeadMapStatus(int dc_deadmap) {  };
      virtual void         SetEPTCut(float e_pt) {  };
      virtual void         SetN0Cut(int n0) {  };
      virtual void         SetDispCut(float disp) {  };
      virtual void         SetChi2Npe0Cut(float chi2_npe0) {  };
      virtual void         SetEoverPCut(float eoverp) {  };
      virtual void         SetDepCut(float* dep ) {  };
      virtual void         SetProbCut(float prob) {  };
      virtual void         SetEmcdphiCut(float emcdphi) {  };
      virtual void         SetEmcdzCut(float emcdz) {  };
      virtual void         SetEmcsdphiCut(float emcsdphi) {  };
      virtual void         SetEmcsdzCut(float emcsdz) {  };
      virtual void         SetRichGhostCut(float rich_ghost) {  };
      virtual void         SetEmcChi2Cut(float emc_chi2) {  };
      virtual void         SetEmcEcoreCut(float emc_ecore) {  };
      virtual void         SetEmcProbCut(float emc_prob) {  };
      virtual void         SetEmcDeadMapStatus(int emc_deadmap) {  };

      ClassDef(MyCut,1)  // A track segment
   };
}

#endif /*__MYCUT_H__*/
