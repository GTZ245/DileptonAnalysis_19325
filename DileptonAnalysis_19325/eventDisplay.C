#include <fstream>
#include <TH1.h>
#include <TH2.h>
#include <TH3.h>
#include "THmulf.h"
#include <TFile.h>
#include <TCanvas.h>
#include <TMath.h>
#include <TGraph.h>
#include <vector>
#include <TVector3.h>
#include <TLorentzVector.h>
#include <iterator>
#include <TString.h>
#include <THistPainter.h>
#include <TH3F.h>

#include "THmulf.h"

#include "PreviousEvent.h"
#include "PHCompositeNode.h"
#include "PHIODataNode.h"
#include "PHPoint.h"
#include "MyEvent.h"
#include "MyCut.h"
#include "Run14AuAuCut.h"
#include "Run15Cut.h"
#include "eventDisplay.h"

#include "phool.h"

//Global Includes
#include "getClass.h"
#include "PHGlobal.h"
#include "recoConsts.h"
#include "Fun4AllServer.h"
#include "Fun4AllReturnCodes.h"
#include "ReactionPlaneCalibv1.h"
#include "ReactionPlaneObject.h"
#include "ReactionPlaneSngl.h"
#include "RpConst.h"
#include "VtxOut.h"
#include "RpSumXYObject.h"
#include "RpSnglSumXY.h"
#include "Bbc.hh"
#include "BbcRaw.h"
#include "BbcOut.h"
#include "BbcCalib.hh"
#include "BbcGeo.hh"
#include "RunToTime.hh"
#include "SvxClusterList.h"
#include "SvxCluster.h"

//Trigger/Header Includes
#include "utiCentrality.h"
#include "TrigLvl1.h"
#include "TriggerHelper.h"
#include "RunHeader.h"

//Track Includes
#include "PHSnglCentralTrack.h"
#include "PHCentralTrack.h"
#include "PHCentralTrackv24.h"
#include "PHSnglCentralTrackv24.h"

//EMCal includes
#include "emcClusterContainer.h"
#include "emcClusterContent.h"

//McSingle
#include "McEvalSingleList.h"

//Svx includes
#include "SvxSegmentList.h"
#include "SvxSegment.h"
#include "SvxCentralTrack.h"
#include "SvxCentralTrackList.h"
#include "SvxClusterInfo.h"
#include "SvxClusterContainer.h"
#include "PadCluster.h"

typedef PHIODataNode <PHObject>   PHObjectNode_t;
typedef PHIODataNode <PHCentralTrack>   PHCentralTrackNode_t;

#include "Math/Polynomial.h"
#include "Math/Interpolator.h"

#include <boost/foreach.hpp>

static const double Me = 0.000510998918;  // Particle Data Group 7-25-2004
static const double Me2 = Me*Me;

using namespace DileptonAnalysis;

namespace DileptonAnalysis
{
    eventDisplay::eventDisplay(const char *outfile) : 
            SubsysReco("eventDisplay")
            
    {  
        f = NULL;
        rc = NULL;
        se = NULL;
        
        cut = NULL;
        phg = NULL;
        _Trig_ptr = NULL;
        trk = NULL;
        emccont = NULL;
        header  = NULL;

        vtxout = NULL;
        rp      = NULL;
        rpsngl  = NULL;
        d_peve = NULL;
        
        svxseglist = NULL;
        svxcentraltrackssngl = NULL;
        svxhitlist = NULL;

        bbcraw = NULL;
        bbccalib = NULL;

        mctrk   = NULL;
        
        ncalls = -9999;
        runno = -9999;
        runselection = 15;
        systemselection = 0;
        bbczcut_val = 10;
        cent_cut = 0;
        
        mc_mode = 0;
        debug_mode = 0;

        counter = 0;
        
        OutFileName = outfile;
        
        return;
    }

    eventDisplay::~eventDisplay()
    { 
        delete f;  
        delete cut;
        delete bbccalib;
    }

    int eventDisplay::Init(PHCompositeNode *topNode)
    {        

        std::cout << "Working on Init" << std::endl;

        se = Fun4AllServer::instance();

        std::cout << "se = Fun4AllServer::instance();" << std::endl;

        rc = recoConsts::instance();

        std::cout << "rc = recoConsts::instance();" << std::endl;

        mc_mode         = rc->get_IntFlag("RD_TO_MC", 0);
        
        runselection    = rc->get_IntFlag("RD_RUN_SELECTION", 0);
        systemselection = rc->get_IntFlag("RD_SYSTEM_SELECTION", 0);
        
        bbczcut_val     = rc->get_DoubleFlag("RD_BBCZCUT_VAL", 10);
        cent_cut        = rc->get_IntFlag("RD_CENTCUT", 0);

        std::cout<<"run "<<runselection<<" @ system ";
        if ( runselection==14 && systemselection==0 ) std::cout<<"Au+Au"<<std::endl;
        if ( runselection==15 ) std::cout<<"p+p/Au"<<std::endl;

        std::cout<<"BBCZ cut value is "<<bbczcut_val<<"cm"<<std::endl;

        std::cout<<"Enable centrality cut? (discard event with invalid centrality) ";
        if ( cent_cut ) std::cout<<"Yes"<<std::endl; else std::cout<<"No"<<std::endl;

        debug_mode = rc->get_IntFlag("QA_DEBUG", 0);

        std::cout << "Defining system selection criteria" << std::endl;
        if ( runselection==14 && systemselection==0 ) cut = new Run14AuAuCut();
        if ( runselection==15 ) cut = new Run15Cut();

        return 0;

    }

	int eventDisplay::InitRun(PHCompositeNode *topNode)
	{
		std::cout << "eventDisplay::InitRun..." << std::endl; 
        std::cout<<"get run header info"<<std::endl;
        header = findNode::getClass<RunHeader>(topNode,"RunHeader");
        if( !header )
        {
            std::cout<<"can't find RunHeader"<<std::endl; 
            exit(1);
        }

        runno = header->get_RunNumber();
        std::cout<<"runno is "<<runno<<std::endl;

        // set BbcCalib
        bbccalib = new BbcCalib();

        int bbccalib_version = 4002; // after Run5 and Field_ON
        std::cout << "Set BbcCalib: run number= " << runno << ", version of BbcCalib = " << bbccalib_version << std::endl;
        RunToTime* runTime = RunToTime::instance();
        PHTimeStamp* ts( runTime->getBeginTime(runno) );
        PHTimeStamp tstart = *ts;
        
        bbccalib->restore(tstart, bbccalib_version);
        delete ts;

        ncalls = 0;

        return 0;
	}

	int eventDisplay::process_event(PHCompositeNode *topNode)
	{

        std::ofstream ofs;

		//real data
		ncalls++;

        //std::cout << "Making histogram for good event " << counter << std::endl;
        if(counter > 100) return 0;

		if ((ncalls)%10==0)
		{
			std::cout << "Event process = " << ncalls << std::endl;
		}

		//===================================================================
		//                          Check Nodes
		//=================================================================== 
		if ( GetNodes(topNode) == DISCARDEVENT ) return DISCARDEVENT;

		//===================================================================
		//                        ZDC coincidence
		//=================================================================== 
		float zdc1 = phg->getZdcEnergyN();
		float zdc2 = phg->getZdcEnergyS();
		float zdcz = phg->getZdcZVertex();
		bool isZDCOK = (zdc1>0 && zdc2>0 && zdcz > -9000);
		if ( mc_mode == 0 && runselection != 15 && !isZDCOK ) {if(debug_mode) std::cout << "CHECK! ZDC" << std::endl; return DISCARDEVENT;}

		//===================================================================
		//               Check centrality for different triggers
		//=================================================================== 
        float bbcz = phg->getBbcZVertex();
        float percent = phg->getCentrality();

        if ( mc_mode == 1 || runselection == 15 ) assert(cent_cut==0);
        if ( cent_cut && mc_mode == 0 && (percent < 0 || percent > 93) ) {if(debug_mode) std::cout << "CHECK! centrality" << std::endl; return DISCARDEVENT;} // just a safeguard
        
        
		//===================================================================
		//                           Event Info
		//===================================================================
		if ( mc_mode == 0 && !trigger_selection() ) {if(debug_mode) std::cout << "CHECK! trigger" << std::endl; return DISCARDEVENT;}
        if ( mc_mode == 0 && fabs(bbcz)>bbczcut_val ) {if(debug_mode) std::cout << "CHECK! BBCz" << std::endl; return DISCARDEVENT;}
        
        //Tick Cut === from Run14VtxVnAna.C
        double pticks[3] = {0.,};
        for( int i = 0; i < 3; i++ ) {
            if(d_peve == NULL) pticks[i] = -999;
            else pticks[i] = d_peve->get_clockticks(i);
        }

        if( mc_mode == 0 && runselection == 14 && ((50<pticks[0] && pticks[0]<120) || (700<pticks[1] && pticks[1]<780)) ){
            if(debug_mode) std::cout << "Tick Cut failed" << std::endl;
            event.ClearEvent();
            return DISCARDEVENT;
        }

        int nelectron = 0;
        for (int itrk_reco = 0; itrk_reco < int( trk->get_npart() ); ++itrk_reco){
	  if(cut->applySingleCutDilep(topNode,trk,itrk_reco)) nelectron++;
        }


        float x = -999; float y = -999; float z = -999;

        bool out = false;
        if(svxcentraltrackssngl->get_nCentralTracks() > 1 && trk->get_npart() > 2 && nelectron > 0) out = true;

        char name[60];
        sprintf(name, "event_info_%d.dat", counter);
        if(out){

            ofs.open(name); //, std::ofstream::out | std::ofstream::app);
            counter++;
        }

        PHPoint precisevtx  = vtxout->get_Vertex("SVX");
        x = precisevtx.getX();
        y = precisevtx.getY();
        z = precisevtx.getZ();

        if(out)ofs << x << "\t" << y << "\t" << z << std::endl;
        if(out)ofs << "0" << "\t" << "0" << "\t" << bbcz << std::endl;

        //===================================================================
        //                         Fill SVX hits
        //===================================================================
        std::cout << "Number of hits : " << svxhitlist->get_nClusters() << std::endl;
        
        if(out) ofs << svxhitlist->get_nClusters() << endl;

        for(int ihit = 0; ihit < svxhitlist->get_nClusters() ; ihit++){

            SvxCluster *svxhit = svxhitlist->get_Cluster(ihit);

            if(svxhit==NULL) { std::cout << "cluster NULL : " << ihit << std::endl; continue;}

            x = svxhit->get_xyz_global(0);
            y = svxhit->get_xyz_global(1);
            z = svxhit->get_xyz_global(2);

            if(out)std::cout << x << "\t" << y << "\t" << z << std::endl;
            if(out)ofs << x << "\t" << y << "\t" << z << "\t" << svxhit->get_layer() << endl;
                        
        }

        if(out)std::cout << std::endl;
        if(out)std::cout << std::endl;


        //===================================================================
        //                         Fill SVXSegment hits
        //===================================================================
        std::cout << "Number of segment : " << svxseglist->get_nSegments() << std::endl;

        if(out) ofs << svxseglist->get_nSegments() << endl;

        for (int itrk_svx = 0; itrk_svx < int( svxseglist->get_nSegments() ); ++itrk_svx){
            
            SvxSegment* svxseg = svxseglist->get_segment(itrk_svx);

            if(out)std::cout << svxseg->get3Momentum(0) << "\t" << svxseg->get3Momentum(1) << "\t" << svxseg->get3Momentum(2) << "\t" << svxseg->IsPositive() <<  std::endl;
            if(out)ofs << svxseg->get3Momentum(0) << "\t" << svxseg->get3Momentum(1) << "\t" << svxseg->get3Momentum(2) << "\t" << svxseg->IsPositive() <<  std::endl;

            
        }

        if(out)std::cout << std::endl;
        if(out)std::cout << std::endl;


        //===================================================================
        //                         Fill SVXCentralTrack hits
        //===================================================================
        std::cout << "Number of svx central tracks : " << svxcentraltrackssngl->get_nCentralTracks() << std::endl;

        if(out) ofs << svxcentraltrackssngl->get_nCentralTracks() << endl;

        for (int itrk_svx = 0; itrk_svx < int( svxcentraltrackssngl->get_nCentralTracks() ); ++itrk_svx){

            SvxCentralTrack* svxcntrltrk = svxcentraltrackssngl->getCentralTrack(itrk_svx);
            
            if(out) ofs << svxcntrltrk->getNhits() << endl;

            int nclust = svxcntrltrk->getNhits();
            if(nclust <= 0) continue;

            for (int iclust = 0; iclust < nclust; ++iclust){
                SvxClusterInfo *info = svxcntrltrk->getClusterInfo(iclust);
                if(info == NULL) continue;

                int clusterID      = info->getClusterId();
                if(svxhitlist == NULL) { std::cout << "searchSvxHit: svxhitlist is NULL!" << std::endl; continue;}

                int nhit = svxhitlist->get_nClusters();

                for(int ihit = 0; ihit < nhit; ihit++) {         
    
                    SvxCluster *svxhit = svxhitlist->get_Cluster(ihit);

                    if(svxhit==NULL) { std::cout << "cluster NULL : " << ihit << std::endl; continue;}

                    if(svxhit->get_hitID() == clusterID){

                        x = svxhit->get_xyz_global(0);
                        y = svxhit->get_xyz_global(1);
                        z = svxhit->get_xyz_global(2);

                        if(out)std::cout << x << "\t" << y << "\t" << z << "\t" << svxcntrltrk->getDchIndex() << std::endl;
                        if(out)ofs << x << "\t" << y << "\t" << z << "\t" << svxhit->get_layer() << "\t" << svxcntrltrk->getDchIndex() << "\t" << svxcntrltrk->get3MomentumAtPrimaryVertex(0) << "\t" << svxcntrltrk->get3MomentumAtPrimaryVertex(1) << "\t" << svxcntrltrk->get3MomentumAtPrimaryVertex(2) << endl;
                    }
                }
            }
        }

        if(out)std::cout << std::endl;
        if(out)std::cout << std::endl;

        //===================================================================
        //                         Add PHCentralTrack vectors
        //===================================================================

        TVector3 track;

        std::cout << "Number of PH central tracks : " << trk->get_npart() << std::endl;

        if(out) ofs << trk->get_npart() << endl;
        
        for (int itrk_reco = 0; itrk_reco < int( trk->get_npart() ); ++itrk_reco){

            bool good = (trk->get_quality(itrk_reco) == 63 || trk->get_quality(itrk_reco) == 51 || trk->get_quality(itrk_reco) == 31) && fabs(trk->get_zed(itrk_reco)) < 75;
            bool electron = cut->applySingleCutDilep(topNode, trk, itrk_reco);

            float mag  = 30;
            float phi0 = trk->get_phi0(itrk_reco);
            float the0 = trk->get_the0(itrk_reco);

            track.SetMagThetaPhi(mag, the0, phi0);

            x = track.X();
            y = track.Y();
            z = track.Z();

            if(out)std::cout << x << "\t" << y << "\t" << z << std::endl;
            //if(out) ofs << x << "\t" << y << "\t" << z << "\t" << good << endl;
            if(out) ofs << phi0 << "\t" << the0 << "\t" << trk->get_mom(itrk_reco) << "\t" << good << "\t" << electron << "\t" << trk->get_charge(itrk_reco) << endl;

        }

        ofs.close();
		return 0;
	}

    

	int eventDisplay::GetNodes(PHCompositeNode *topNode)
	{

        d_peve = findNode::getClass<PreviousEvent>(topNode, "PreviousEvent"); // Tick

		phg = findNode::getClass<PHGlobal>(topNode,"PHGlobal");
		if ( !phg )
		{
			std::cout<<"can't find PHGlobal "<<std::endl;
			return DISCARDEVENT;
		}    

		_Trig_ptr = findNode::getClass<TrigLvl1>(topNode, "TrigLvl1");
		if ( !_Trig_ptr )
		{
			std::cout << PHWHERE << "can't find TrigLvl1 Node" << std::endl;
			return DISCARDEVENT;;
		}

		trk = findNode::getClass<PHCentralTrack>(topNode,"PHCentralTrack");
		if ( !trk )
		{
			std::cout<<"can't find PHCentraltrack "<<std::endl;
			return DISCARDEVENT;
		}

        emccont = findNode::getClass<emcClusterContainer>(topNode, "emcClusterContainer");
        if( !emccont )
        {
            std::cout<<"can't find emcClusterContainer "<<std::endl;
            return DISCARDEVENT;//exit(1);
        }

		header = findNode::getClass<RunHeader>(topNode,"RunHeader");
		if ( !header )
        {
            cout<<"can't find RunHeader"<<endl;
            return DISCARDEVENT;
        }

	    bbcraw = findNode::getClass<BbcRaw>(topNode, "BbcRaw");
        if ( !bbcraw )
        {
            std::cout<<"can't find BbcRaw "<<std::endl;
            return DISCARDEVENT;
        }

        vtxout = findNode::getClass<VtxOut>(topNode,"VtxOut");
        if( !vtxout ) 
        { 
            std::cout<< "VtxOut node not found." << std::endl; 
            return DISCARDEVENT;
        }

        svxseglist = findNode::getClass<SvxSegmentList>(topNode,"SvxSegmentList");
        if( !svxseglist ) 
        {   
            std::cout << "SvxSegmentList node not found." << std::endl; 
            return DISCARDEVENT;
        }
   
        svxcentraltrackssngl = findNode::getClass<SvxCentralTrackList>( topNode, "SvxCentralTrackList");
        if ( !svxcentraltrackssngl ) 
        { 
            std::cout << PHWHERE << " No SINGLE SvxCentralTrackList object found." << std::endl; 
            return DISCARDEVENT; 
        }

        svxhitlist = findNode::getClass<SvxClusterList>(topNode, "SvxClusterList");
        if(svxhitlist==NULL) { 

            std::cout << PHWHERE << " SvxClusterList node not found." << std::endl; 
            return DISCARDEVENT; 
        }

        if (mc_mode > 0) mctrk = findNode::getClass<McEvalSingleList>(topNode,"McSingle");
        if (mc_mode==1 && !mctrk)
        { // McSingle need special library to be copied to EMCal embedding
            std::cout<<"can't find McSingle "<<std::endl;
            return 0;//exit(1);
        }

		return EVENT_OK;        
	}

	bool eventDisplay::trigger_selection()
	{
		int TRIGGERBIT = rc->get_IntFlag("TRIGGER_BIT", 4);
		int trigscaled_on = _Trig_ptr->get_lvl1_trigscaled_bit(TRIGGERBIT);

		if ( !trigscaled_on ) return false;

		return true;
	}

	int eventDisplay::End(PHCompositeNode *topNode)
	{
        std::cout<<"writing histograms"<<std::endl;
        
        std::cout<<"end of End"<<std::endl;
        return 0;
		
	}
}
    
