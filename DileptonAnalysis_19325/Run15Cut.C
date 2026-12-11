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
#include "Run15Cut.h"

#include "TOAD.h"
#include <iostream>
#include <fstream>

#include "McEvalSingleList.h"
#include "dc_dead_map.h"

static const double Me = 0.000510998918;  // Particle Data Group 7-25-2004
static const double Me2 = Me*Me;
static const double c = 299792458;

ClassImp(DileptonAnalysis::Run15Cut)

using namespace DileptonAnalysis;

namespace DileptonAnalysis
{

    bool Run15Cut::applyEventCut(PHCompositeNode *topNode)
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
            return false;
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
            return 0;
        }

        emcClusterContainer *emccont = findNode::getClass<emcClusterContainer>(topNode, "emcClusterContainer");
        if( !emccont )
        {
            std::cout<<"can't find emcClusterContainer "<<std::endl;
            return 0;
        }

        int ntrack = 0, ncluster = 0;
        for (int itrk_reco = 0; itrk_reco < int( d_trk->get_npart() ); ++itrk_reco){
                		
	        if ( applySingleCutDilep(topNode, d_trk, itrk_reco) ){
                ntrack++;
            }
        }

        for (int iclus = 0; iclus < int( emccont->size() ); iclus++){
            emcClusterContent* emc = emccont->getCluster(iclus);
            if ( applyClusterCut(emc) ){ 
                ncluster++;
            }
        }

        if ( ntrack < 1 ) return false;
        return true;
    }

    
  bool Run15Cut::applySingleCutDilep(PHCompositeNode* topNode, PHCentralTrack* d_trk, int itrk)
    {

      double px = d_trk->get_px(itrk);
      double py = d_trk->get_py(itrk);
      double pz = d_trk->get_pz(itrk);
      double p = sqrt(px*px + py*py + pz*pz);
      double pT = sqrt(px*px + py*py);
      double ecore = d_trk->get_ecore(itrk);
      int arm = d_trk->get_dcarm(itrk);
      double alpha = d_trk->get_alpha(itrk);
      double phi = d_trk->get_phi(itrk);
      double zed = d_trk->get_zed(itrk);
      double board = -999;
      int emcid = d_trk->get_emcid(itrk);
      if(emcid<0) return false;
      if(arm == 0) board = (3.72402-phi+0.008047*cos(phi+0.87851))/0.01963496;
      else if(arm == 1) board = (0.573231+phi-0.0046*cos(phi+0.05721))/0.01963496;
      if(board < -99) return false; 
      bool dead_area = DCdeadArea(alpha, phi, board, zed); //Apply the DC Dead Map for Run15
      if(dead_area) return false;

        //Timing cut is to remove the pile up events.

	    emcClusterContainer *emccont = findNode::getClass<emcClusterContainer>(topNode, "emcClusterContainer");
	    if( !emccont )
	    {
	        std::cout<<"can't find emcClusterContainer "<<std::endl;
	        return 0;                                                                                          
	    }
        
	    emcClusterContent* emc = emccont->getCluster(emcid);
	    double TOF = emc->tofcorr();
	    d_trk->set_temc(itrk, TOF);

        // Below are all the Electron Identification Cuts

        bool pass_quality0 = true, pass_quality1 = true, pass_quality2 = true;
        if ( QUALITY[0]>-99 && d_trk->get_quality(itrk)!=QUALITY[0] ) pass_quality0 = false;
        if ( QUALITY[1]>-99 && d_trk->get_quality(itrk)!=QUALITY[1] ) pass_quality1 = false;
        if ( QUALITY[2]>-99 && d_trk->get_quality(itrk)!=QUALITY[2] ) pass_quality2 = false;
        if ( !pass_quality0 && !pass_quality1 && !pass_quality2 ) return false;
	if ( fabs(d_trk->get_zed(itrk)) > 75 ) return false;

	if ( E_PT>-99 && pT<E_PT ) return false;
	if ( N0>-99 && d_trk->get_n0(itrk)<N0 ) return false;
	if ( DISP>-99 && d_trk->get_disp(itrk)>=DISP ) return false;
	if ( CHI2_NPE0>-99 && (d_trk->get_chi2(itrk)/d_trk->get_npe0(itrk))>=CHI2_NPE0 ) return false;
	if ( EMCDPHI>-99 && fabs(d_trk->get_emcdphi(itrk))>=EMCDPHI ) return false;
	if ( EMCDZ>-99 && fabs(d_trk->get_emcdz(itrk))>=EMCDZ ) return false;
	if ( EOVERP>-99 && ecore/p <= EOVERP ) return false;
	if ( PROB>-99 && d_trk->get_prob(itrk)<=PROB ) return false;
        
        return true;
    }

  bool Run15Cut::applyEventCutZeroField(PHCompositeNode *topNode)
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
	return false;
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
	return 0;
      }

    emcClusterContainer *emccont = findNode::getClass<emcClusterContainer>(topNode, "emcClusterContainer");
    if( !emccont )
      {
	std::cout<<"can't find emcClusterContainer "<<std::endl;
	return 0;
      }

    int ntrack = 0, ncluster = 0;
    for (int itrk_reco = 0; itrk_reco < int( d_trk->get_npart() ); ++itrk_reco){

      if ( applySingleCutDilepZeroField(topNode, d_trk, itrk_reco) ){
	ntrack++;
      }
    }

    for (int iclus = 0; iclus < int( emccont->size() ); iclus++){
      emcClusterContent* emc = emccont->getCluster(iclus);
      if ( applyClusterCut(emc) ){
	ncluster++;
      }
    }

    if ( ntrack < 1 ) return false;
    return true;
  }



  bool Run15Cut::applySingleCutDilepZeroField(PHCompositeNode* topNode, PHCentralTrack* d_trk, int itrk)
  {

    
    int emcid = d_trk->get_emcid(itrk);
    if(emcid<0) return false;
    
    emcClusterContainer *emccont = findNode::getClass<emcClusterContainer>(topNode, "emcClusterContainer");
    if( !emccont )
      {
	std::cout<<"can't find emcClusterContainer "<<std::endl;
	return 0;
      }

    emcClusterContent* emc = emccont->getCluster(emcid);
    double TOF = emc->tofcorr();
    d_trk->set_temc(itrk, TOF);

    // Below are all the Electron Identification Cuts                                                                                                                                                                                                                       

    bool pass_quality0 = true, pass_quality1 = true, pass_quality2 = true;
    if ( QUALITY[0]>-99 && d_trk->get_quality(itrk)!=QUALITY[0] ) pass_quality0 = false;
    if ( QUALITY[1]>-99 && d_trk->get_quality(itrk)!=QUALITY[1] ) pass_quality1 = false;
    if ( QUALITY[2]>-99 && d_trk->get_quality(itrk)!=QUALITY[2] ) pass_quality2 = false;
    if ( !pass_quality0 && !pass_quality1 && !pass_quality2 ) return false;
    if ( fabs(d_trk->get_zed(itrk)) > 75 ) return false;

    return true;

  }

    
    bool Run15Cut::applyClusterCut(emcClusterContent* emc)
    {         
        int sector = -9999;
        emc->arm() == 0 ? sector = emc->sector() : sector = 7 - emc->sector();
     
        if (EMC_PROB > -99 && fabs(emc->prob_photon()) <= EMC_PROB) return false;
        if (EMC_ECORE > -99 && emc->ecore() <= EMC_ECORE) return false;
        if (EMC_CHI2 > -99 && emc->chi2() >= EMC_CHI2) return false;
        
        return true;
    }
    
}
