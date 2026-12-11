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
#include <TProfile2D.h>
#include <TProfile3D.h>
#include <iterator>
#include <TString.h>

#include "THmulf.h"

#include "PreviousEvent.h"
#include "PHCompositeNode.h"
#include "PHIODataNode.h"
#include "PHPoint.h"
#include "MyEvent.h"
#include "MyCut.h"
#include "Run14AuAuCut.h"
#include "Run15Cut_noVTX.h"
#include "Run12CuAuCut.h"
#include "TTreeMaker_noVTX.h"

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
#include "RpSumXYObject.h"
#include "RpSnglSumXY.h"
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
#include "ErtOut.h"

//McSingle
#include "McEvalSingleList.h"

//For EMCal embedding
#include "emcNodeHelper.h"
#include "emcContainerT.h"
#include "emcGeaTrackContainer.h"
#include "emcGeaTrackContent.h"
#include "emcGeaClusterContainer.h"
#include "emcGeaClusterContent.h"
#include "emcGeaTowerContainer.h"
#include "emcGeaTowerContent.h"
#include "emcGeaDepositHolder.h"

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
	TTreeMaker_noVTX::TTreeMaker_noVTX(const char *outfile) : 
		SubsysReco("TTreeMaker_noVTX")

	{  
		T = NULL;
		f = NULL;
		rc = NULL;
		se = NULL;

		cut = NULL;
		run14AuAuCut = NULL;//will be used for distance veto
		phg = NULL;
		_Trig_ptr = NULL;
		trk = NULL;
		emccont = NULL;
		ertout = NULL;
		header  = NULL;

		vtxout = NULL;
		rp      = NULL;
		rpsngl  = NULL;
		sumxy   = NULL;

		bbcraw = NULL;
		bbccalib = NULL;
		bbcgeo = NULL;

		mctrk   = NULL;
		emcgeatrk = NULL;
		emctrk = NULL;
		emcgeaclus = NULL;
		emcclus = NULL;
		emcgeatower = NULL;

		hnevts = NULL;
		hcent = NULL;

		ncalls = -9999;
		runno = -9999;
		runselection = 14;
		systemselection = 0;
		bbczcut_val = 30;
		cent_cut = 0;

		reaction_plane = 0;
		recalibrator = 0;
		ith_xoff = 0;
		ith_yoff = 0;

		mc_mode = 0;
		debug_mode = 1;
		is_ert = 0;

		trk_fill = 0;
		clr_fill = 0;
		mctrk_fill = 0;
		mcclr_fill = 0;

		OutFileName = outfile;


		for (int igrp = 0; igrp < ngrp; ++igrp)
		{
			for (int icent = 0; icent < ncent; ++icent)
			{
				for (int ipmt = 0; ipmt < 128; ++ipmt)
				{
					correction_ratio[igrp][icent][ipmt] = 1.;
				}
			}
		}

		for (int isub = 0; isub < nsub; ++isub)
		{
			for (int ibbcz = 0; ibbcz < nbbcz; ++ibbcz)
			{
				h2d_phi_bin_corr[ibbcz][isub] = NULL;
			}

			for (int ioff = 0; ioff < noff; ++ioff)
			{
				for (int ihar = 1; ihar < nhar; ++ihar)
				{
					tp2d_Qx_offset[ioff][isub][ihar] = NULL;
					tp2d_Qy_offset[ioff][isub][ihar] = NULL;
					for (int iorder = 1; iorder < norder; ++iorder)
					{
						tp2d_flat_sin[ioff][isub][ihar][iorder] = NULL;
						tp2d_flat_cos[ioff][isub][ihar][iorder] = NULL;
					}
				}
			}
		}

		for (int ipmt = 0; ipmt < 128; ++ipmt)
		{
			for (int igrp = 0; igrp < ngrp; ++igrp)
			{
				const_pedestal[ipmt][igrp] = -9999;
				const_mip[ipmt][igrp] = -9999;
			}
		}

		return;
	}

	TTreeMaker_noVTX::~TTreeMaker_noVTX()
	{ 
		delete f;  
		delete cut;
		delete run14AuAuCut;
		delete bbccalib;
		delete bbcgeo;
	}

	int TTreeMaker_noVTX::Init(PHCompositeNode *topNode)
	{        
		se = Fun4AllServer::instance();

		f = new TFile(OutFileName.c_str(),"RECREATE");

		T = new TTree("T","Tree with my events");
		T->Branch("MyEvent",&event);

		rc = recoConsts::instance();

		mc_mode         = rc->get_IntFlag("RD_TO_MC", 0);

		runselection    = rc->get_IntFlag("RD_RUN_SELECTION", 0);
		systemselection = rc->get_IntFlag("RD_SYSTEM_SELECTION", 0);

		bbczcut_val     = rc->get_DoubleFlag("RD_BBCZCUT_VAL", 20);
		cent_cut        = rc->get_IntFlag("RD_CENTCUT", 0);

		trk_fill         = rc->get_IntFlag("FILL_TRKS", 0);
		clr_fill         = rc->get_IntFlag("FILL_CLRS", 0);
		mctrk_fill       = rc->get_IntFlag("FILL_MCTRK", 0);
		mcclr_fill       = rc->get_IntFlag("FILL_MCCLR", 0);

		reaction_plane  = rc->get_IntFlag("RD_REACTION_PLANE", 0);
		recalibrator    = rc->get_IntFlag("EP_RECALIBRATOR", 0);
		ith_xoff        = rc->get_IntFlag("EP_XOFF", 0);
		ith_yoff        = rc->get_IntFlag("EP_YOFF", 0);

		std::cout<<"run "<<runselection<<" @ system ";
		if ( runselection==14 && systemselection==0 ) std::cout<<"Au+Au"<<std::endl;
		if ( runselection==15 ) std::cout<<"p+p/Au"<<std::endl;
		if ( runselection==12 ) std::cout<<"Cu+Au"<<std::endl;

		std::cout<<"BBCZ cut value is "<<bbczcut_val<<"cm"<<std::endl;

		std::cout<<"Enable centrality cut? (discard event with invalid centrality) ";
		if ( cent_cut ) std::cout<<"Yes"<<std::endl; else std::cout<<"No"<<std::endl;

		debug_mode = rc->get_IntFlag("QA_DEBUG", 0);
		if(debug_mode) std::cout << "Debug mode on" << std::endl; else std::cout << "Debug mode off" << std::endl;

		std::cout<<"Save reation plane info? "; if (reaction_plane) std::cout<<"Yes"<<std::endl; else std::cout<<"No"<<std::endl;
		std::cout<<"If so, using which recalibrator for event plane? "<<std::endl;
		if ( recalibrator==0 ) std::cout<<"using Takashi's recalibrator"<<std::endl;
		if ( recalibrator==1 )
		{
			std::cout<<"using Wenqing's recalibrator"<<std::endl;
			std::cout<<"total offset for BBC south set to be ("<<BBCs_xoff[ith_xoff]<<","<<BBCs_yoff[ith_yoff]<<")mm"<<std::endl;
			std::cout<<"total offset for BBC north set to be ("<<BBCn_xoff[ith_xoff]<<","<<BBCn_yoff[ith_yoff]<<")mm"<<std::endl;
		}

		if ( runselection==14 ) {
			cut = new Run14AuAuCut();
			run14AuAuCut = new Run14AuAuCut();
		}
		if ( runselection==15 ) cut = new Run15Cut_noVTX();
		if ( runselection==12 ) cut = new Run12CuAuCut();


		if(trk_fill) std::cout << "Writing out PHCentralTracks" << std::endl;
		if(clr_fill) std::cout << "Writing out EMCalClusters" << std::endl;
		if(mctrk_fill) std::cout << "Writing out MC Tracks" << std::endl;
		if(mcclr_fill) std::cout << "Writing out MC Clusters" << std::endl;

		hnevts = new TH1D("hnevts", "Event counter", 10, -0.5, 9.5);
		hcent = new TH2D("hcent", "centrality", 100, -0.5, 99.5, 500, -50.0, 50.0);
		return 0;

	}

	int TTreeMaker_noVTX::InitRun(PHCompositeNode *topNode)
	{
		T->Reset();

		std::cout << "TTreeMaker_noVTX::InitRun..." << std::endl; 
		std::cout<<"get run header info"<<std::endl;
		header = findNode::getClass<RunHeader>(topNode,"RunHeader");
		if( !header )
		{
			std::cout<<"can't find RunHeader"<<std::endl; 
			exit(1);
		}

		runno = header->get_RunNumber();
		std::cout<<"runno is "<<runno<<std::endl;

		if (recalibrator==1)
		{
			std::cout<<"read in hists and profiles for event plane recalibration"<<std::endl;
			read_in_recal_consts();
			read_in_txt_for_phi_bin_correction();
			read_in_profiles_for_recenter();
			read_in_profiles_for_flatten();
		}

		// set BbcCalib
		bbccalib = new BbcCalib();
		bbcgeo = new BbcGeo();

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

	int TTreeMaker_noVTX::process_event(PHCompositeNode *topNode)
	{
		//real data
		ncalls++;
		if ((ncalls)%5000==0)
		{
			std::cout << "Event process = " << ncalls << std::endl;
		}

		hnevts->Fill(0);

		//===================================================================
		//                          Check Nodes
		//=================================================================== 
		if ( GetNodes(topNode) == DISCARDEVENT ) {if(debug_mode) std::cout << "topNode not found" << std::endl; return DISCARDEVENT;}

		hnevts->Fill(1);

		//===================================================================
		//                        ZDC coincidence
		//=================================================================== 
		//float zdc1 = phg->getZdcEnergyN();
		//float zdc2 = phg->getZdcEnergyS();
		//float zdcz = phg->getZdcZVertex();
		//bool isZDCOK = (zdc1>0 && zdc2>0 && zdcz > -9000);
		//if ( mc_mode == 0 && !isZDCOK ) {if(debug_mode) std::cout << "CHECK! ZDC" << std::endl; return DISCARDEVENT;}
		//if ( mc_mode == 0 && (runselection == 12) && !isZDCOK ) {if(debug_mode) std::cout << "CHECK! ZDC" << std::endl; return DISCARDEVENT;}

		hnevts->Fill(2);

		//===================================================================
		//               Check centrality for different triggers
		//=================================================================== 
		float bbcz = phg->getBbcZVertex();
		float percent = phg->getCentrality();

		if ( mc_mode == 1 || runselection == 15 ) assert(cent_cut==0);
		if ( cent_cut && mc_mode == 0 && (percent < 0 || percent > 93) ) {if(debug_mode) std::cout << "CHECK! centrality" << std::endl; return DISCARDEVENT;} // just a safeguard

		if(runselection == 15 && systemselection == 0) percent = 1;
		hnevts->Fill(3);

		//===================================================================
		//                           Event Info
		//===================================================================
		if ( mc_mode == 0 && !trigger_selection() ) {if(debug_mode) std::cout << "CHECK! trigger" << std::endl; return DISCARDEVENT;}
		hnevts->Fill(4);

		if ( mc_mode == 0 && fabs(bbcz)>bbczcut_val ) {if(debug_mode) std::cout << "CHECK! BBCz" << std::endl; return DISCARDEVENT;}
		hnevts->Fill(5);

		if ( mc_mode == 0 && fabs(bbcz)<bbczcut_val ){hnevts->Fill(6); hcent->Fill(percent,bbcz);}

		if (mc_mode == 0 && (_Trig_ptr->get_lvl1_trigscaled_bit(7) || _Trig_ptr->get_lvl1_trigscaled_bit(8))) is_ert = 1;
		if (mc_mode == 0 && (_Trig_ptr->get_lvl1_trigscaled_bit(4))) is_ert = 0;


		//===================================================================
		//                         set event variables
		//===================================================================

		if(debug_mode) std::cout << "Analysis event : " << ncalls << " with BBCz = " << bbcz << std::endl;

		set_event(topNode); 

		return 0;
	}

	void TTreeMaker_noVTX::set_event(PHCompositeNode *topNode)
	{

		hnevts->Fill(7);

		if (!(cut->applyEventCut(topNode))) return;

		event.ClearEvent();

		hnevts->Fill(8);

		if (mc_mode > 0 && mctrk_fill > 0) fill_mctrks_to_myevent(topNode);
		if (mc_mode > 0 && mcclr_fill > 0) fill_mcclrs_to_myevent(topNode);

		if(trk_fill) fill_PHCentralTrks_to_myevent(topNode);
		if(clr_fill) fill_clusters_to_myevent(topNode);

		if (mc_mode == 0 && event.GetNtrack() == 0 && event.GetNcluster() == 0) return;

		float bbcq = phg->getBbcChargeN() + phg->getBbcChargeS();
		float bbcz = phg->getBbcZVertex();

		event.SetEvtNo(ncalls);
		event.SetRunNumber(runno);
		event.SetBBCcharge(bbcq);
		event.SetVtxZ(bbcz);
		event.SetCentrality(phg->getCentrality());
		event.SetBBCchargeN(phg->getBbcChargeN());
		event.SetBBCchargeS(phg->getBbcChargeS());
		event.SetBBCtimeN(phg->getBbcTimeN());
		event.SetBBCtimeS(phg->getBbcTimeS());

		/*
		   PHPoint precisevtx  = vtxout->get_Vertex("SVX");

		   float precise_x = precisevtx.getX();
		   float precise_y = precisevtx.getY();
		   float precise_z = precisevtx.getZ();

		   event.SetPreciseX(precise_x);
		   event.SetPreciseY(precise_y);
		   event.SetPreciseZ(precise_z);
		   */

		if (reaction_plane) set_reaction_plane(ith_yoff);

		T->Fill();

		return;

	}

	void TTreeMaker_noVTX::fill_PHCentralTrks_to_myevent(PHCompositeNode *topNode)
	{
		if (event.GetNtrack()!=0) return; // tracks already filled

		cut->Reset();

		if(debug_mode) std::cout << "Number of PHCentralTracks = " << trk->get_npart() << std::endl;

		for (int itrk_reco = 0; itrk_reco < int( trk->get_npart() ); ++itrk_reco){

			if ( cut->applySingleCut(trk, itrk_reco) ){

				MyTrack newTrack;

				newTrack.SetTrkId(itrk_reco);
				newTrack.SetArm( trk->get_dcarm(itrk_reco) );
				newTrack.SetDCSide( trk->get_dcside(itrk_reco) );
				newTrack.SetSect( trk->get_sect(itrk_reco) );
				newTrack.SetQ(trk->get_charge(itrk_reco));
				newTrack.SetPt( sqrt(pow(trk->get_px(itrk_reco),2) + pow(trk->get_py(itrk_reco),2)));
				newTrack.SetPhiDC( trk->get_phi(itrk_reco) );
				newTrack.SetPhi0( trk->get_phi0(itrk_reco) );
				newTrack.SetThe0( trk->get_the0(itrk_reco) );
				newTrack.SetZDC( trk->get_zed(itrk_reco) );
				newTrack.SetAlpha( trk->get_alpha(itrk_reco) );
				newTrack.SetEmcId( trk->get_emcid(itrk_reco) );
				//newTrack.SetEcore( trk->get_ecore(itrk_reco) );
				newTrack.SetN0( trk->get_n0(itrk_reco) );
				if(mc_mode == 0)newTrack.SetDep( trk->get_dep(itrk_reco) );
				newTrack.SetProb( trk->get_prob(itrk_reco) );
				newTrack.SetEmcdz( trk->get_emcdz(itrk_reco) );
				newTrack.SetEmcdphi( trk->get_emcdphi(itrk_reco) );
				newTrack.SetCrkphi( trk->get_center_phi(itrk_reco) );
				newTrack.SetCrkz( trk->get_center_z(itrk_reco) );
			
				newTrack.SetEmcx( trk->get_pemcx(itrk_reco) );
        			newTrack.SetEmcy( trk->get_pemcy(itrk_reco) );
        			newTrack.SetEmcz( trk->get_pemcz(itrk_reco) );
				
				newTrack.SetEmcTower( trk->get_sect(itrk_reco), trk->get_ysect(itrk_reco),trk->get_zsect(itrk_reco) );
				newTrack.SetTOFE( trk->get_ttof(itrk_reco) );

				newTrack.SetEmcTOF(-999);
				if(trk->get_emcid(itrk_reco) >= 0){
					emcClusterContent* emc = emccont->getCluster(trk->get_emcid(itrk_reco));
					newTrack.SetEmcTOF( emc->tofcorr()); 
					newTrack.SetE( emc->e());
					newTrack.SetEcore(emc->ecore());
				}


				//   find true info of the reconstructed charged track
				int true_mcsingletrk = -99999;
				if(mc_mode > 0 && mctrk_fill > 0){

					true_mcsingletrk = associate_McSingleTrack_to_PHCentralTrack(itrk_reco);

				}

				newTrack.SetMcId(true_mcsingletrk);

				event.AddTrack( newTrack );
			}
		}
	}



	void  TTreeMaker_noVTX::fill_clusters_to_myevent(PHCompositeNode *topNode){

		if (event.GetNcluster()!=0) return; // clusters already filled

		if(debug_mode) std::cout << "Number of EMCalClusters = " << emccont->size() << std::endl;

		//run14AuAuCut = new Run14AuAuCut();

		cut->Reset();
		for (int iclus = 0; iclus < int( emccont->size() ); iclus++){

			emcClusterContent* emc = emccont->getCluster(iclus);


			if ( cut->applyClusterCut(emc) ){

				MyCluster newCluster;

				int photon_from_trk = -999;
				int isERT = -9;
				int emcid = emc->id();
				float dist_sig=-9999;//minimum sigmalized distance between track and clusters
				float dist_el=-9999;
				//   find true info of the reconstructed charged track
				int true_mccluster = -99999;
				if(mc_mode > 0){

					true_mccluster = associate_McCluster_to_clusters(emcid);
					if(debug_mode && true_mccluster == 1) std::cout << "McCluster found with emcid " << emcid << std::endl; 
				}

				// if(true_mccluster == 0) continue;
				//dist_sig=run14AuAuCut->sigmalized_dist(trk,0,emc);//initialize the minimum sigmalized distance
				for (int itrk_reco = 0; itrk_reco < int( trk->get_npart() ); ++itrk_reco){ 
					if ( emcid == trk->get_emcid(itrk_reco) ) photon_from_trk = itrk_reco;

					//if(dist_sig>run14AuAuCut->sigmalized_dist(trk,itrk_reco,emc)){
					if((trk->get_quality(itrk_reco)==31 || trk->get_quality(itrk_reco)==63) && fabs(trk->get_zed(itrk_reco))<75
							&& trk->get_n0(itrk_reco)>=0&&trk->get_dep(itrk_reco)<5&&trk->get_dep(itrk_reco)>-2&&sqrt(pow(trk->get_px(itrk_reco),2) + pow(trk->get_py(itrk_reco),2))>0.2)
						dist_sig=run14AuAuCut->sigmalized_dist(trk,itrk_reco,emc);//sigmalized distance between tracks and clusters
					//}

					//if(trk->get_n0(itrk_reco)>2) dist_el=run14AuAuCut->sigmalized_dist(trk,itrk_reco,emc);
					float dist_veto_check=run14AuAuCut->sigmalized_dist(trk,itrk_reco,emc);
					if(dist_veto_check<8.0) dist_el=dist_veto_check;

				}
				int sector = -999;
				emc->arm() == 1 ? sector = emc->sector() : sector = 7 - emc->sector(); 

				newCluster.SetID( emc->id() );
				newCluster.SetX( emc->x() );
				newCluster.SetY( emc->y() );
				newCluster.SetZ( emc->z() );
				newCluster.SetE( emc->e() );
				newCluster.SetEcore( emc->ecore() );
				newCluster.SetProb( emc->prob_photon() );
				newCluster.SetTof( emc->tofcorr() );
				newCluster.SetChi2( emc->chi2() );
				newCluster.SetTower( sector, emc->iypos(), emc->izpos() );

				// set ert bit

				if(is_ert){

					ErtOut* ertout = findNode::getClass<ErtOut>(topNode, "ErtOut");

					if(!ertout){

						isERT = 0;

					} else {

						int _arm = emc->arm();
						int _sector = emc->sector();

						int _ypos = emc->iypos();
						int _zpos = emc->izpos();

						int ert_sm = (_arm == 1 && _sector < 2)  ?  _ypos/12*8 + _zpos/12  :  _ypos/12*6 + _zpos/12;
						//// 0:4x4a&&BBCLL1, 1:4x4b, 2:4x4c&&BBCLL1, 3:2x2, 4:RICH

						isERT = 0;

						if(_Trig_ptr->get_lvl1_trigscaled_bit(7) && ertout->get_ERTbit(0, _arm, _sector, ert_sm)) isERT = isERT + 1;
						if(_Trig_ptr->get_lvl1_trigscaled_bit(8) && ertout->get_ERTbit(2, _arm, _sector, ert_sm)) isERT = isERT + 10; 
					}
				}

				if(mc_mode > 0) isERT = 0;

				newCluster.SetInfo( isERT, photon_from_trk);
				newCluster.SetSigmalizedTrackDistance(dist_sig);
				newCluster.SetSigmalizedElectronTrackDistance(dist_el);
				newCluster.SetMcId(true_mccluster);

				event.AddCluster( newCluster );

			}
		}
	}


	void  TTreeMaker_noVTX::fill_mctrks_to_myevent(PHCompositeNode *topNode){

		if (event.GetNMcTrack()!=0) return; 

		if(debug_mode && mc_mode > 0) std::cout << "Number of McTracks = " << mctrk->get_McEvalSingleTrackN() << std::endl;

		McTrack newTrack;
		newTrack.SetEventId(ncalls);
		event.AddMcTrack( newTrack );

		for (int itrk_mc = 0; itrk_mc < int( mctrk->get_McEvalSingleTrackN() ); itrk_mc++){ 

			McTrack newTrack;

			newTrack.SetMcIndex(mctrk->get_mctrackid(itrk_mc));
			newTrack.SetParticleID( mctrk->get_particleid(itrk_mc) );
			newTrack.SetParentID( mctrk->get_parentid(itrk_mc) );
			newTrack.SetPrimaryID( mctrk->get_primaryid(itrk_mc) );
			newTrack.SetGen( mctrk->get_generation(itrk_mc) );

			// true mom
			newTrack.SetPx( mctrk->get_momentumx(itrk_mc) );
			newTrack.SetPy( mctrk->get_momentumy(itrk_mc) );
			newTrack.SetPz( mctrk->get_momentumz(itrk_mc) );

			newTrack.SetParentPx( mctrk->get_parentmomentumx(itrk_mc) );
			newTrack.SetParentPy( mctrk->get_parentmomentumy(itrk_mc) );
			newTrack.SetParentPz( mctrk->get_parentmomentumz(itrk_mc) );

			newTrack.SetPrimaryPx( mctrk->get_primarymomentumx(itrk_mc) );
			newTrack.SetPrimaryPy( mctrk->get_primarymomentumy(itrk_mc) );
			newTrack.SetPrimaryPz( mctrk->get_primarymomentumz(itrk_mc) );

			// vertex
			newTrack.SetVertexx( mctrk->get_vertexx(itrk_mc) );
			newTrack.SetVertexy( mctrk->get_vertexy(itrk_mc) );
			newTrack.SetVertexz( mctrk->get_vertexz(itrk_mc) );

			newTrack.SetParentVertexx( mctrk->get_parentvertexx(itrk_mc) );
			newTrack.SetParentVertexy( mctrk->get_parentvertexy(itrk_mc) );
			newTrack.SetParentVertexz( mctrk->get_parentvertexz(itrk_mc) );

			newTrack.SetPrimaryVertexx( mctrk->get_primaryvertexx(itrk_mc) );
			newTrack.SetPrimaryVertexy( mctrk->get_primaryvertexy(itrk_mc) );
			newTrack.SetPrimaryVertexz( mctrk->get_primaryvertexz(itrk_mc) );

			// reco info @ DC (not exactly the same as in PHCentralTrack)
			newTrack.SetPhiDC( mctrk->get_phi(itrk_mc) );
			newTrack.SetPhi0( mctrk->get_phi0(itrk_mc) );
			newTrack.SetThe0( mctrk->get_theta0(itrk_mc) );
			newTrack.SetZDC( mctrk->get_zed(itrk_mc) );
			newTrack.SetAlpha( mctrk->get_alpha(itrk_mc) );

			event.AddMcTrack( newTrack );
		}
	}


	void  TTreeMaker_noVTX::fill_mcclrs_to_myevent(PHCompositeNode *topNode){

		if (event.GetNMcCluster()!=0) return; 

		McCluster newCluster;
		newCluster.SetEventId(ncalls);
		event.AddMcCluster( newCluster );

		emcGeaClusterContainer* emccont_gea = dynamic_cast< emcGeaClusterContainer* >( emccont );

		if(debug_mode) std::cout << "Number of McClusters = " << emccont_gea->size() << std::endl;

		for (int iclus = 0; iclus < int( emccont_gea->size() ); iclus++){

			emcGeaClusterContent* temp_c = emccont_gea->get(iclus);
			if(!temp_c) continue;

			if(debug_mode) std::cout << "Looking at clusters with id " << temp_c->id() <<  std::endl;

			emcGeaTrackContent* assc_trk = NULL;
			emc_tracklist_t trk_candidates = temp_c->get_track_list(); // get track list

			if (trk_candidates.size()==0) {
				if (debug_mode) std::cout<<"No emcGeaTracks found!!!"<<std::endl;
				assc_trk = NULL;
			}

			else if (trk_candidates.size()==1){
				emc_tracklist_t::iterator i = trk_candidates.begin();
				assc_trk = emcgeatrk->find(*i);

				if (debug_mode) std::cout<<"trks deposit energy: pid "<<assc_trk->get_pid()<<" gen "<<assc_trk->get_anclvl()<<" edep "<<temp_c->get_edep_bytrack(*i)<<" ekin "<<assc_trk->get_ekin()<<" true mom ("<<assc_trk->get_px()<<","<<assc_trk->get_py()<<","<<assc_trk->get_pz()<<")"<<" birth place ("<<assc_trk->get_x()<<","<<assc_trk->get_y()<<","<<assc_trk->get_z()<<")"<<" true impact ("<<assc_trk->get_impx()<<","<<assc_trk->get_impy()<<","<<assc_trk->get_impz()<<")"<<std::endl;  
			}

			else{

				float edepMax = -9999;
				emcGeaTrackContent* max_trk = NULL;
				BOOST_FOREACH(const emc_tracklist_t::value_type &i, trk_candidates)
				{
					float edeposit = temp_c->get_edep_bytrack(i);
					emcGeaTrackContent* temp_trk = emcgeatrk->find(i);

					if (debug_mode) std::cout<<"trks deposit energy: pid "<<temp_trk->get_pid()<<" gen "<<temp_trk->get_anclvl()<<" edep "<<edeposit<<" ekin "<<temp_trk->get_ekin()<<" true mom ("<<temp_trk->get_px()<<","<<temp_trk->get_py()<<","<<temp_trk->get_pz()<<")"<<" birth place ("<<temp_trk->get_x()<<","<<temp_trk->get_y()<<","<<temp_trk->get_z()<<")"<<" true impact ("<<temp_trk->get_impx()<<","<<temp_trk->get_impy()<<","<<temp_trk->get_impz()<<")"<<std::endl; 

					// select the largest energy
					if( edeposit > edepMax )
					{
						max_trk = temp_trk;
						edepMax = edeposit;
					}
				}

				// by default use the trk with largest energy
				assc_trk = max_trk;
			}

			if(assc_trk == NULL) return;

			McCluster newCluster;

			newCluster.SetMcIndex( iclus );
			newCluster.SetParticleID( assc_trk->get_pid() );
			newCluster.SetGen( assc_trk->get_anclvl() );

			int temp_key = assc_trk->get_parent_trkno();
			emcGeaTrackContent* temp_parent = emcgeatrk->find(temp_key);
			if (temp_parent!=NULL) newCluster.SetParentID( temp_parent->get_pid() );

			newCluster.SetEkin( assc_trk->get_ekin() );
			newCluster.SetPx( assc_trk->get_px() );
			newCluster.SetPy( assc_trk->get_py() );
			newCluster.SetPz( assc_trk->get_pz() );
			newCluster.SetImpx( assc_trk->get_impx() );
			newCluster.SetImpy( assc_trk->get_impy() );
			newCluster.SetImpz( assc_trk->get_impz() );

			// vertex
			newCluster.SetVertexx( assc_trk->get_x() );
			newCluster.SetVertexy( assc_trk->get_y() );
			newCluster.SetVertexz( assc_trk->get_z() );

			// associated tower info
			emcGeaTowerContent *assc_tower = NULL;
			assc_tower = associate_tower_to_track(assc_trk);
			if (assc_tower!=NULL) newCluster.SetTowerID( assc_tower->towerid() );

			// associated cluster info
			emcGeaClusterContent *assc_cluster = NULL;
			assc_cluster = associate_cluster_to_track(assc_trk);
			if (assc_cluster!=NULL)
			{
				int assc_sector = -9999;
				assc_cluster->arm() == 0 ? assc_sector = assc_cluster->sector() : assc_sector = 7 - assc_cluster->sector(); 
				newCluster.SetSect( assc_sector );

				float assc_ecore = assc_cluster->ecore();
				if(runselection == 14 && systemselection == 0) nonlinear_correction(assc_sector,assc_ecore);
				newCluster.SetEcore( assc_ecore );
				newCluster.SetE( assc_cluster->e() );
				newCluster.SetClusterID( assc_cluster->id() );
				newCluster.SetIY( assc_cluster->iypos() );
				newCluster.SetIZ( assc_cluster->izpos() );
				newCluster.SetX( assc_cluster->x() );
				newCluster.SetY( assc_cluster->y() );
				newCluster.SetZ( assc_cluster->z() );
				newCluster.SetChi2( assc_cluster->chi2() );
			}

			event.AddMcCluster( newCluster );

		}
	}

	int TTreeMaker_noVTX::associate_McCluster_to_clusters(int _emcid){

		emcGeaClusterContainer *emccont_gea = dynamic_cast< emcGeaClusterContainer* >( emccont );
		for (int iclus = 0; iclus < int( emccont_gea->size() ); iclus++)
		{
			emcGeaClusterContent *temp_c = emccont_gea->get(iclus);
			if (temp_c->get_simfrac() == 0) continue;

			if(_emcid == temp_c->id()) return 1;
		} 

		return 0;

	}

	int TTreeMaker_noVTX::associate_McSingleTrack_to_PHCentralTrack(int _itrk_reco){
		if (!mctrk) return -9999;

		float best_match = 100;
		int best_trk = -9999;
		for (int itrk_mc = 0; itrk_mc < int( mctrk->get_McEvalSingleTrackN() ); ++itrk_mc)
		{ // no single cut for McSingleList
			if (TMath::Abs(mctrk->get_phi(itrk_mc)-trk->get_phi(_itrk_reco))<0.1 && TMath::Abs(mctrk->get_zed(itrk_mc)-trk->get_zed(_itrk_reco))/220.<0.1 && TMath::Abs(mctrk->get_alpha(itrk_mc)-trk->get_alpha(_itrk_reco))<0.1)
			{
				if (debug_mode)
				{
					std::cout<<"McEvalSingleTrack: mcid "<<mctrk->get_mctrackid(itrk_mc)<<" pid "<<mctrk->get_particleid(itrk_mc)<<" mom ("<<mctrk->get_momentumx(itrk_mc)<<","<<mctrk->get_momentumy(itrk_mc)<<","<<mctrk->get_momentumz(itrk_mc)<<") hit position ("<<mctrk->get_phi(itrk_mc)<<","<<mctrk->get_zed(itrk_mc)<<") alpha "<<mctrk->get_alpha(itrk_mc)<<std::endl;
				}

				float new_match = sqrt(pow(mctrk->get_phi(itrk_mc)-trk->get_phi(_itrk_reco),2)+pow((mctrk->get_zed(itrk_mc)-trk->get_zed(_itrk_reco))/220.,2)+pow(mctrk->get_alpha(itrk_mc)-trk->get_alpha(_itrk_reco),2));
				if (new_match<best_match)
				{
					best_match = new_match;
					best_trk = itrk_mc;
				}
			}
		}
		return mctrk->get_mctrackid(best_trk);
	}


	emcGeaTowerContent* TTreeMaker_noVTX::associate_tower_to_track(emcGeaTrackContent* _emctrk)
	{
		emc_towerlist_t tower_list = _emctrk->get_tower_list();
		float edepMax = -9999;
		emcGeaTowerContent* _emctower = NULL;
		BOOST_FOREACH(const emc_towerid_t &itower, tower_list)
		{
			float edep = _emctrk->get_edep_bytower(itower);
			if( edep > edepMax )
			{
				_emctower = emcgeatower->find(itower); // use find(towerID)
				edepMax = edep;
			}
		}
		return _emctower;
	}


	emcGeaClusterContent* TTreeMaker_noVTX::associate_cluster_to_track(emcGeaTrackContent* _emctrk)
	{
		emc_clusterlist_t clus_list = _emctrk->get_cluster_list();
		float edepMax = -9999;
		emcGeaClusterContent* _emcclus = NULL;
		BOOST_FOREACH(const emc_clusterid_t &iclus, clus_list)
		{
			float edep = _emctrk->get_edep_bycluster(iclus);
			if( edep > edepMax )
			{
				_emcclus = emcgeaclus->find(iclus);  // use find(clusterID)
				edepMax = edep;
			}
		}
		return _emcclus;
	}


	void TTreeMaker_noVTX::nonlinear_correction(int is, float& ecore)
	{
		double nonlinear_par_PbSc_Run14AuAu200[4][3] = {{1.003,0.049,1.766},{1.009,0.034,0.804},{1.001,0.114,3.353},{1.,0.,0.}}; // mid, high, low
		double nonlinear_par_PbGl_Run14AuAu200[4][3] = {{1.022,0.083,0.649},{1.136,0.187,0.154},{1.005,0.081,1.204},{1.,0.,0.}}; // mid, high, low

		int isample = 0;

		if(runselection == 14 && systemselection == 0){
			if (is<6) ecore *= nonlinear_par_PbSc_Run14AuAu200[isample][0]/(1+nonlinear_par_PbSc_Run14AuAu200[isample][1]*exp(-nonlinear_par_PbSc_Run14AuAu200[isample][2]*ecore)); // PbSc
			else ecore *= nonlinear_par_PbGl_Run14AuAu200[isample][0]/(1+nonlinear_par_PbGl_Run14AuAu200[isample][1]*exp(-nonlinear_par_PbGl_Run14AuAu200[isample][2]*ecore)); // PbGl
		}
	}


	void TTreeMaker_noVTX::set_reaction_plane(int iyoff)
	{
		if (recalibrator==0)
		{
			// BBC south, north, sum
			float psi2_BBCS = -9999, psi2_BBCN = -9999, psi2_BBC = -9999, psi3_BBCS = -9999, psi3_BBCN = -9999, psi3_BBC = -9999;

			rpsngl = rp->getReactionPlane(RP::calcIdCode(RP::ID_BBC, 0, 1));
			psi2_BBCS = (rpsngl) ? rpsngl->GetPsi() : -9999;
			rpsngl = rp->getReactionPlane(RP::calcIdCode(RP::ID_BBC, 1, 1));
			psi2_BBCN = (rpsngl) ? rpsngl->GetPsi() : -9999;
			rpsngl = rp->getReactionPlane(RP::calcIdCode(RP::ID_BBC, 2, 1));
			psi2_BBC = (rpsngl) ? rpsngl->GetPsi() : -9999;

			rpsngl = rp->getReactionPlane(RP::calcIdCode(RP::ID_BBC, 0, 2));
			psi3_BBCS = (rpsngl) ? rpsngl->GetPsi() : -9999;
			rpsngl = rp->getReactionPlane(RP::calcIdCode(RP::ID_BBC, 1, 2));
			psi3_BBCN = (rpsngl) ? rpsngl->GetPsi() : -9999;
			rpsngl = rp->getReactionPlane(RP::calcIdCode(RP::ID_BBC, 2, 2));
			psi3_BBC = (rpsngl) ? rpsngl->GetPsi() : -9999;

			event.SetPsi2BBC(psi2_BBC);
			event.SetPsi2BBCN(psi2_BBCN);
			event.SetPsi2BBCS(psi2_BBCS);
			event.SetPsi3BBC(psi3_BBC);
			event.SetPsi3BBCN(psi3_BBCN);
			event.SetPsi3BBCS(psi3_BBCS);



			// FVTX, all sectors w/ eta>1.0
			float psi2_FVTXA0S = -9999, psi2_FVTXA0N = -9999, psi2_FVTXA0 = -9999, psi3_FVTXA0S = -9999, psi3_FVTXA0N = -9999, psi3_FVTXA0 = -9999;

			rpsngl = rp->getReactionPlane(RP::calcIdCode(RP::ID_FVT, 40, 1));
			psi2_FVTXA0S = (rpsngl) ? rpsngl->GetPsi() : -9999;
			rpsngl = rp->getReactionPlane(RP::calcIdCode(RP::ID_FVT, 41, 1));
			psi2_FVTXA0N = (rpsngl) ? rpsngl->GetPsi() : -9999;
			rpsngl = rp->getReactionPlane(RP::calcIdCode(RP::ID_FVT, 42, 1));
			psi2_FVTXA0 = (rpsngl) ? rpsngl->GetPsi() : -9999;

			rpsngl = rp->getReactionPlane(RP::calcIdCode(RP::ID_FVT, 40, 2));
			psi3_FVTXA0S = (rpsngl) ? rpsngl->GetPsi() : -9999;
			rpsngl = rp->getReactionPlane(RP::calcIdCode(RP::ID_FVT, 41, 2));
			psi3_FVTXA0N = (rpsngl) ? rpsngl->GetPsi() : -9999;
			rpsngl = rp->getReactionPlane(RP::calcIdCode(RP::ID_FVT, 42, 2));
			psi3_FVTXA0 = (rpsngl) ? rpsngl->GetPsi() : -9999; 

			event.SetPsi2FVTXA0(psi2_FVTXA0);
			event.SetPsi2FVTXA0N(psi2_FVTXA0N);
			event.SetPsi2FVTXA0S(psi2_FVTXA0S);
			event.SetPsi3FVTXA0(psi3_FVTXA0);
			event.SetPsi3FVTXA0N(psi3_FVTXA0N);
			event.SetPsi3FVTXA0S(psi3_FVTXA0S);

		}

		if (recalibrator==1)
		{
			float bbcz = event.GetVtxZ();
			float percent = event.GetCentrality();

			double Qx[nsub][nhar] = {{0}};
			double Qy[nsub][nhar] = {{0}};
			double Qw[nsub][nhar] = {{0}};
			double Psi_out[nsub][nhar] = {{0}};

			for (int ihar = 1; ihar < nhar; ++ihar)
			{
				// BBC pmts
				for (int ipmt = 0; ipmt < 128; ++ipmt)
				{
					short adc = bbcraw->get_Adc(ipmt);
					short tdc = bbcraw->get_Tdc0(ipmt);
					float time0 = bbccalib->getHitTime0(ipmt,tdc,adc);
					float pmt_charge = bbccalib->getCharge(ipmt,adc);
					float pmt_bbcx = bbcgeo->getX(ipmt);
					float pmt_bbcy = bbcgeo->getY(ipmt);

					if ( time0>0 && pmt_charge>0 )
					{
						float recal_pmt_charge = get_recal_charge(ipmt,runno,adc);
						float weight = recal_pmt_charge;

						if (ipmt<64)
						{ // south
							float phi = atan2(pmt_bbcy-BBCs_yoff[iyoff],pmt_bbcx-BBCs_xoff[ith_xoff]);
							assert(phi>-99);
							if (ith_xoff!=0) weight = weight*calculate_phi_bin_correction(ipmt,runno,percent);
							Qx[0][ihar] += weight * cos((ihar+1)*phi);
							Qy[0][ihar] += weight * sin((ihar+1)*phi);
							Qw[0][ihar] += weight;

							Qx[2][ihar] += weight * cos((ihar+1)*phi);
							Qy[2][ihar] += weight * sin((ihar+1)*phi);
							Qw[2][ihar] += weight; 
						}
						else
						{ // north
							float phi = atan2(pmt_bbcy-BBCn_yoff[iyoff],pmt_bbcx-BBCn_xoff[ith_xoff]);
							assert(phi>-99);
							if (ith_xoff!=0) weight = weight*calculate_phi_bin_correction(ipmt,runno,percent);
							Qx[1][ihar] += weight * cos((ihar+1)*phi);
							Qy[1][ihar] += weight * sin((ihar+1)*phi);
							Qw[1][ihar] += weight;

							Qx[2][ihar] += weight * cos((ihar+1)*phi);
							Qy[2][ihar] += weight * sin((ihar+1)*phi);
							Qw[2][ihar] += weight;
						}
					}
				}

				// CNT tracks
				for (int itrk_cnt = 0; itrk_cnt < int( trk->get_npart() ); ++itrk_cnt)
				{
					if ( trk->get_mom(itrk_cnt)!=0 && trk->get_mom(itrk_cnt)<20.0 && trk->get_mom(itrk_cnt)>0.02 && (trk->get_quality(itrk_cnt)==31 || trk->get_quality(itrk_cnt)==63) && fabs(trk->get_zed(itrk_cnt))<75 
							&& trk->get_the0(itrk_cnt)>-100 && trk->get_phi0(itrk_cnt)>-100)
					{
						float phi = trk->get_phi0(itrk_cnt);
						phi = atan2(sin(phi),cos(phi));

						float pt = trk->get_mom(itrk_cnt)*sin(trk->get_the0(itrk_cnt));
						float weight = pt;
						if ( pt<0.0 || pt>2.0 ) weight = 0;

						Qx[3][ihar] += weight * cos((ihar+1)*phi);
						Qy[3][ihar] += weight * sin((ihar+1)*phi);
						Qw[3][ihar] += weight;
					}
				}  

				// FVTX clusters (clusters not saved in DST, directly read in Q vectors here)
				for (int idet = 0; idet < 40; ++idet)
				{
					int idcode = RP::calcIdCode(RP::ID_FVT,idet,ihar);
					RpSnglSumXY *s_rp = sumxy->getRpSumXY(idcode); // need to make sure this is not caibrated yet!!!!!!!!!
					if( s_rp==NULL )
					{
						std::cout<<"No Qvector :"<<RP::ID_FVT<<" "<<idet<<" "<<ihar<<std::endl;
						return;
					}

					if(idcode>=0)
					{
						// S and N layer by layer recalibration for two different eta range (16 in total)
						int ifvtx = idet%5; // different eta range, 0-4
						int ifvtxl = (idet/5)%4; // different station (layer), 0-3
						if ( idet<20 && ifvtx<4 )
						{ // south, |eta| 1-3
							Qx[ifvtxl+4][ihar] += s_rp->QVector(0);
							Qy[ifvtxl+4][ihar] += s_rp->QVector(1);
							Qw[ifvtxl+4][ihar] += s_rp->Weight();

							Qx[ifvtxl+20][ihar] += s_rp->QVector(0);
							Qy[ifvtxl+20][ihar] += s_rp->QVector(1);
							Qw[ifvtxl+20][ihar] += s_rp->Weight();

							Qx[24][ihar] += s_rp->QVector(0);
							Qy[24][ihar] += s_rp->QVector(1);
							Qw[24][ihar] += s_rp->Weight();

							Qx[26][ihar] += s_rp->QVector(0);
							Qy[26][ihar] += s_rp->QVector(1);
							Qw[26][ihar] += s_rp->Weight();
						}
						if ( idet>=20 && ifvtx<4 )
						{ // north, |eta| 1-3
							Qx[ifvtxl+4+4][ihar] += s_rp->QVector(0);
							Qy[ifvtxl+4+4][ihar] += s_rp->QVector(1);
							Qw[ifvtxl+4+4][ihar] += s_rp->Weight();

							Qx[ifvtxl+20][ihar] += s_rp->QVector(0);
							Qy[ifvtxl+20][ihar] += s_rp->QVector(1);
							Qw[ifvtxl+20][ihar] += s_rp->Weight();

							Qx[25][ihar] += s_rp->QVector(0);
							Qy[25][ihar] += s_rp->QVector(1);
							Qw[25][ihar] += s_rp->Weight();

							Qx[26][ihar] += s_rp->QVector(0);
							Qy[26][ihar] += s_rp->QVector(1);
							Qw[26][ihar] += s_rp->Weight();
						}
						if ( idet<20 && ifvtx<3 && ifvtx>0 )
						{ // south, |eta| 1.5-2.5
							Qx[ifvtxl+4+8][ihar] += s_rp->QVector(0);
							Qy[ifvtxl+4+8][ihar] += s_rp->QVector(1);
							Qw[ifvtxl+4+8][ihar] += s_rp->Weight();
						}
						if ( idet>=20 && ifvtx<3 && ifvtx>0 )
						{ // north, |eta| 1.5-2.5
							Qx[ifvtxl+4+12][ihar] += s_rp->QVector(0);
							Qy[ifvtxl+4+12][ihar] += s_rp->QVector(1);
							Qw[ifvtxl+4+12][ihar] += s_rp->Weight();
						}
					}
				}

				// calculating Psi_{EP} with all the corrections
				for (int isub = 0; isub < nsub; ++isub)
				{
					Qx[isub][ihar] = Qx[isub][ihar]/Qw[isub][ihar];
					Qy[isub][ihar] = Qy[isub][ihar]/Qw[isub][ihar];
					Qx[isub][ihar] = (Qx[isub][ihar]-calculate_Qx_offset(ith_xoff+iyoff*nxoff,isub,ihar,percent,bbcz))/calculate_Qx_RMS(ith_xoff+iyoff*nxoff,isub,ihar,percent,bbcz);
					Qy[isub][ihar] = (Qy[isub][ihar]-calculate_Qy_offset(ith_xoff+iyoff*nxoff,isub,ihar,percent,bbcz))/calculate_Qy_RMS(ith_xoff+iyoff*nxoff,isub,ihar,percent,bbcz);
					Psi_out[isub][ihar] = calculate_flat_Psi(ith_xoff+iyoff*nxoff,isub,ihar,percent,bbcz,Qx[isub][ihar],Qy[isub][ihar]);
				}
			}
			event.SetPsi2BBCS(Psi_out[0][1]);
			event.SetPsi2BBCN(Psi_out[1][1]);
			event.SetPsi2BBC(Psi_out[2][1]);
			event.SetPsi3BBCS(Psi_out[0][2]);
			event.SetPsi3BBCN(Psi_out[1][2]);
			event.SetPsi3BBC(Psi_out[2][2]);

			event.SetPsi2FVTXA0S(Psi_out[24][1]);
			event.SetPsi2FVTXA0N(Psi_out[25][1]);
			event.SetPsi2FVTXA0(Psi_out[26][1]);
			event.SetPsi3FVTXA0S(Psi_out[24][2]);
			event.SetPsi3FVTXA0N(Psi_out[25][2]);
			event.SetPsi3FVTXA0(Psi_out[26][2]);
		}
	}

	int TTreeMaker_noVTX::GetNodes(PHCompositeNode *topNode)
	{

		//  d_peve = findNode::getClass<PreviousEvent>(topNode, "PreviousEvent"); // Tick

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
			return DISCARDEVENT;
		}

		header = findNode::getClass<RunHeader>(topNode,"RunHeader");
		if ( !header )
		{
			cout<<"can't find RunHeader"<<endl;
			return DISCARDEVENT;
		}

		bbcraw = findNode::getClass<BbcRaw>(topNode, "BbcRaw");
		if ( recalibrator==1 && !bbcraw )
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


		if (reaction_plane && recalibrator==0)
		{
			rp = findNode::getClass<ReactionPlaneObject>(topNode, "ReactionPlaneObject");
			if( !rp )
			{
				std::cout<<"can't find ReactionPlaneObject "<<std::endl;
				return DISCARDEVENT;//exit(1);
			}
		}

		if (reaction_plane && recalibrator==1)
		{
			sumxy = findNode::getClass<RpSumXYObject>(topNode,"CntRpSumXYObject");
			if(!sumxy)
			{
				std::cout<< PHWHERE << "Could not find the RpSumXYObject!"<< std::endl;
				return DISCARDEVENT;
			}
		}

		if (mc_mode > 0) mctrk = findNode::getClass<McEvalSingleList>(topNode,"McSingle");
		if ( mctrk_fill > 0 && mc_mode == 1 && !mctrk){

			std::cout<<"can't find McSingle "<<std::endl;
			return 0;
		}

		if (mc_mode > 0){

			emcgeatrk = emcNodeHelper::getObject<emcGeaTrackContainer>("emcGeaTrackContainer", topNode);
			if (!emcgeatrk){

				std::cout<<"can't find emcGeaTrackContainer"<<std::endl;
				return 0;
			}
			emcgeaclus = emcgeatrk->GetClusters();
			emcgeatower = emcgeatrk->GetTowers();
		}

		return EVENT_OK;        
	}


	bool TTreeMaker_noVTX::read_in_txt_for_phi_bin_correction()
	{
		TOAD toad_loader("PhotonConversionAnalysis");
		std::string fname = toad_loader.location("f_Run14AuAu_EP_phibin.txt");
		std::ifstream read_correction( fname.c_str() );
		if ( !read_correction.is_open() )
		{
			std::cout<<"Abort. Fail to read in files for phi bin correction..."<<fname<<std::endl;
			exit(0);
		}
		std::cout<<"succeed to read in files for phi bin correction..."<<std::endl;

		int temp_grp = 0, temp_cent = 0, temp_pmt = 0;
		double temp_ratio = 0;
		std::cout<<"reading correction factors: "<<std::endl;
		while (read_correction >> temp_grp >> temp_cent >> temp_pmt >> temp_ratio)
		{
			if (temp_grp>=1) correction_ratio[temp_grp-1][temp_cent][temp_pmt] = 1/temp_ratio;
		}
		read_correction.close();

		return true;
	}

	bool TTreeMaker_noVTX::read_in_profiles_for_recenter()
	{
		TOAD toad_loader("PhotonConversionAnalysis");
		std::string fname = toad_loader.location("f_Run14AuAu_EP_recent_pro106.root");
		TFile* f_Run14AuAu_EP_recent = new TFile(fname.c_str());
		if (!f_Run14AuAu_EP_recent)
		{
			std::cout<<"Fail to read in files for recentering..."<<std::endl;
			return false;
		}
		std::cout<<"succeed to read in files for recentering..."<<std::endl;

		for (int ioff = 0; ioff < noff; ++ioff)
		{
			for (int ihar = 1; ihar < nhar; ++ihar)
			{
				for (int isub = 0; isub < nsub; ++isub)
				{
					if (isub<3)
					{
						tp2d_Qx_offset[ioff][isub][ihar] = (TProfile2D*)f_Run14AuAu_EP_recent->Get(Form("tp2d_Qx_offset_%d_%d_%d_%d",runno,ioff,isub,ihar));
						tp2d_Qy_offset[ioff][isub][ihar] = (TProfile2D*)f_Run14AuAu_EP_recent->Get(Form("tp2d_Qy_offset_%d_%d_%d_%d",runno,ioff,isub,ihar));
					}
					else if (ioff==0)
					{
						tp2d_Qx_offset[ioff][isub][ihar] = (TProfile2D*)f_Run14AuAu_EP_recent->Get(Form("tp2d_Qx_offset_%d_%d_%d_%d",runno,ioff,isub,ihar));
						tp2d_Qy_offset[ioff][isub][ihar] = (TProfile2D*)f_Run14AuAu_EP_recent->Get(Form("tp2d_Qy_offset_%d_%d_%d_%d",runno,ioff,isub,ihar));
					}
				}
			}
		}

		return true;
	}

	bool TTreeMaker_noVTX::read_in_profiles_for_flatten()
	{
		TOAD toad_loader("PhotonConversionAnalysis");
		std::string fname = toad_loader.location("f_Run14AuAu_EP_flat_pro106.root");
		TFile* f_Run14AuAu_EP_flat = new TFile(fname.c_str());
		if (!f_Run14AuAu_EP_flat)
		{
			std::cout<<"Fail to read in files for flattening..."<<std::endl;
			return false;
		}
		std::cout<<"succeed to read in files for flattening..."<<std::endl;

		for (int ioff = 0; ioff < noff; ++ioff)
		{
			for (int ihar = 1; ihar < nhar; ++ihar)
			{
				for (int isub = 0; isub < nsub; ++isub)
				{
					for (int iorder = 1; iorder < norder; ++iorder)
					{
						if (isub<3)
						{
							tp2d_flat_sin[ioff][isub][ihar][iorder] = (TProfile2D*)f_Run14AuAu_EP_flat->Get(Form("tp2d_flat_sin_%d_%d_%d_%d_%d",runno,ioff,isub,ihar,iorder));
							tp2d_flat_cos[ioff][isub][ihar][iorder] = (TProfile2D*)f_Run14AuAu_EP_flat->Get(Form("tp2d_flat_cos_%d_%d_%d_%d_%d",runno,ioff,isub,ihar,iorder));
						}
						else if (ioff==0)
						{
							tp2d_flat_sin[ioff][isub][ihar][iorder] = (TProfile2D*)f_Run14AuAu_EP_flat->Get(Form("tp2d_flat_sin_%d_%d_%d_%d_%d",runno,ioff,isub,ihar,iorder));
							tp2d_flat_cos[ioff][isub][ihar][iorder] = (TProfile2D*)f_Run14AuAu_EP_flat->Get(Form("tp2d_flat_cos_%d_%d_%d_%d_%d",runno,ioff,isub,ihar,iorder));
						}
					}
				}
			}
		}

		return true;
	}

	double TTreeMaker_noVTX::calculate_phi_bin_correction(int PmtIndx, int run_num, float cent)
	{
		// for BBC, compatible with offset correction
		int _icent = (int)(cent/5);
		int _igrp = get_recal_group(run_num);

		return correction_ratio[_igrp-1][_icent][PmtIndx];
	}

	double TTreeMaker_noVTX::calculate_Qx_offset(int ioff, int isub, int ihar, float cent, float bbcz)
	{
		if (isub>2)
		{
			ioff = 0;
		}

		if (!tp2d_Qx_offset[ioff][isub][ihar])
		{
			if (ncalls<10) std::cout<<"no Qx offset TProfile for detector "<<isub<<" & "<<ihar+1<<"th order harmonics"<<std::endl;
			return 0;
		}

		int icent = tp2d_Qx_offset[ioff][isub][ihar]->GetXaxis()->FindBin(cent);
		int ibbcz = tp2d_Qx_offset[ioff][isub][ihar]->GetYaxis()->FindBin(bbcz);

		return tp2d_Qx_offset[ioff][isub][ihar]->GetBinContent(icent,ibbcz);
	}

	double TTreeMaker_noVTX::calculate_Qy_offset(int ioff, int isub, int ihar, float cent, float bbcz)
	{
		if (isub>2)
		{
			ioff = 0;
		}

		if (!tp2d_Qy_offset[ioff][isub][ihar])
		{
			if (ncalls<10) std::cout<<"no Qy offset TProfile for detector "<<isub<<" & "<<ihar+1<<"th order harmonics"<<std::endl;
			return 0;
		}

		int icent = tp2d_Qy_offset[ioff][isub][ihar]->GetXaxis()->FindBin(cent);
		int ibbcz = tp2d_Qy_offset[ioff][isub][ihar]->GetYaxis()->FindBin(bbcz);

		return tp2d_Qy_offset[ioff][isub][ihar]->GetBinContent(icent,ibbcz);
	}

	double TTreeMaker_noVTX::calculate_Qx_RMS(int ioff, int isub, int ihar, float cent, float bbcz)
	{
		if (isub>2)
		{
			ioff = 0;
		}

		if (!tp2d_Qx_offset[ioff][isub][ihar])
		{
			if (ncalls<10) std::cout<<"no Qx offset TProfile for detector "<<isub<<" & "<<ihar+1<<"th order harmonics"<<std::endl;
			return 0;
		}

		int ibin = tp2d_Qx_offset[ioff][isub][ihar]->FindBin(cent,bbcz);

		return tp2d_Qx_offset[ioff][isub][ihar]->GetBinError(ibin)*sqrt(tp2d_Qx_offset[ioff][isub][ihar]->GetBinEntries(ibin));
	}

	double TTreeMaker_noVTX::calculate_Qy_RMS(int ioff, int isub, int ihar, float cent, float bbcz)
	{
		if (isub>2)
		{
			ioff = 0;
		}

		if (!tp2d_Qy_offset[ioff][isub][ihar])
		{
			if (ncalls<10) std::cout<<"no Qy offset TProfile for detector "<<isub<<" & "<<ihar+1<<"th order harmonics"<<std::endl;
			return 0;
		}

		int ibin = tp2d_Qy_offset[ioff][isub][ihar]->FindBin(cent,bbcz);

		return tp2d_Qy_offset[ioff][isub][ihar]->GetBinError(ibin)*sqrt(tp2d_Qy_offset[ioff][isub][ihar]->GetBinEntries(ibin));
	}

	double TTreeMaker_noVTX::calculate_flat_Psi(int ioff, int isub, int ihar, float cent, float bbcz, double Qx, double Qy)
	{
		if (isub>2)
		{
			ioff = 0;
		}

		double Psi_out = atan2(Qy,Qx)/(ihar+1);    
		double delta_Psi = 0;
		double coeff_sin[norder] = {0};
		double coeff_cos[norder] = {0};
		for (int iorder = 1; iorder < norder; ++iorder)
		{
			if (!tp2d_flat_sin[ioff][isub][ihar][iorder] || !tp2d_flat_cos[ioff][isub][ihar][iorder])
			{
				if (ncalls<10) std::cout<<"no "<<iorder<<"th order flattening coefficients TProfile for detector "<<isub<<" & "<<ihar+1<<"th order harmonics"<<std::endl;
				continue;
			}

			int icent = tp2d_flat_sin[ioff][isub][ihar][iorder]->GetXaxis()->FindBin(cent);
			int ibbcz = tp2d_flat_sin[ioff][isub][ihar][iorder]->GetYaxis()->FindBin(bbcz);

			coeff_sin[iorder] = (-2.0/(iorder*(ihar+1)))*(tp2d_flat_sin[ioff][isub][ihar][iorder]->GetBinContent(icent,ibbcz));
			coeff_cos[iorder] = (2.0/(iorder*(ihar+1)))*(tp2d_flat_cos[ioff][isub][ihar][iorder]->GetBinContent(icent,ibbcz));

			delta_Psi += coeff_sin[iorder]*cos((ihar+1)*iorder*Psi_out)+coeff_cos[iorder]*sin((ihar+1)*iorder*Psi_out);
		}
		Psi_out += delta_Psi;
		Psi_out = atan2(sin((ihar+1)*Psi_out),cos((ihar+1)*Psi_out))/(ihar+1);

		return Psi_out;
	}

	bool TTreeMaker_noVTX::read_in_recal_consts()
	{
		TOAD toad_loader("PhotonConversionAnalysis");
		std::string fname = toad_loader.location("BbcRecalConsts.txt");
		std::ifstream read_consts( fname.c_str() );
		if ( !read_consts.is_open() )
		{
			std::cout<<"Abort. Fail to read in BBC recalibration constants... "<<fname<<std::endl;
			exit(0);
		}

		int _pmt = 0, _rungrp = 0;
		float _ped = 0, _mip = 0;
		std::cout<<"reading BBC recalibration constants... "<<std::endl;
		while (read_consts >> _pmt >> _rungrp >> _ped >> _mip)
		{
			const_pedestal[_pmt][_rungrp] = _ped;
			const_mip[_pmt][_rungrp] = _mip;
		}
		read_consts.close();

		return true;
	}

	int TTreeMaker_noVTX::get_recal_group(int run_num)
	{
		if (run_num <= runno_grp1[nrun_grp1-1]) return 1;
		else if (run_num <= runno_grp2[nrun_grp2-1]) return 2;
		else if (run_num <= runno_grp3[nrun_grp3-1]) return 3;
		else if (run_num <= runno_grp4[nrun_grp4-1]) return 4;
		else if (run_num <= runno_grp5[nrun_grp5-1]) return 5;
		else if (run_num <= runno_grp6[nrun_grp6-1]) return 6;
		else if (run_num <= runno_grp7[nrun_grp7-1]) return 7;
		else if (run_num <= runno_grp8[nrun_grp8-1]) return 8;
		else if (run_num <= runno_grp9[nrun_grp9-1]) return 9;
		else if (run_num <= runno_grp10[nrun_grp10-1]) return 10;
		else if (run_num <= runno_grp11[nrun_grp11-1]) return 11;
		else if (run_num <= runno_grp12[nrun_grp12-1]) return 12;
		else if (run_num <= runno_grp13[nrun_grp13-1]) return 13;
		else if (run_num <= runno_grp14[nrun_grp14-1]) return 14;
		else if (run_num <= runno_grp15[nrun_grp15-1]) return 15;
		else if (run_num <= runno_grp16[nrun_grp16-1]) return 16;

		return 0; // no match
	}

	float TTreeMaker_noVTX::get_recal_charge(int PmtIndx, int run_num, int ADC)
	{
		int _grp = get_recal_group(run_num);
		float _ped = const_pedestal[PmtIndx][_grp-1];
		float _mip = const_mip[PmtIndx][_grp-1];

		return (ADC-_ped)/(_mip-_ped);
	}


	bool TTreeMaker_noVTX::trigger_selection()
	{
		int TRIGGERBIT = rc->get_IntFlag("TRIGGER_BIT", 4);
		int trigscaled_on = _Trig_ptr->get_lvl1_trigscaled_bit(TRIGGERBIT);

		if ( !trigscaled_on ) return false;

		return true;
	}

	int TTreeMaker_noVTX::End(PHCompositeNode *topNode)
	{
		std::cout<<"creating trees"<<std::endl;
		//f = new TFile(OutFileName.c_str(),"RECREATE");

		std::cout<<"creating trees"<<std::endl;

		f->cd();
		hnevts->Write();
		hcent->Write();
		T->Write();
		f->Write();
		f->Close();

		std::cout<<"end of End"<<std::endl;
		return 0;

	}
}

