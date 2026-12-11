#include <TH1.h>
#include <TH2.h>
#include <TH3.h>
#include <TF1.h>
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
#include <TRandom.h>
#include "THmulf.h"

#include "PreviousEvent.h"
#include "PHCompositeNode.h"
#include "PHIODataNode.h"
#include "PHPoint.h"
#include "MyEvent.h"
#include "MyCut.h"
#include "Run14AuAuCut.h"
#include "Run15Cut.h"
#include "Run12CuAuCut.h"
#include "TTreeMaker.h"

#include "phool.h"

//Global Includes
#include "getClass.h"
#include "PHGlobal.h"
#include "recoConsts.h"
#include "Fun4AllServer.h"
#include "Fun4AllReturnCodes.h"
#include "VtxOut.h"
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

// For VTX Hits
#include "SvxClusterInfo.h"
#include "SvxClusterContainer.h"
#include "PadCluster.h"
#include "SvxSegmentList.h"
#include "SvxSegment.h"
#include "SvxCentralTrack.h"
#include "SvxCentralTrackList.h"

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
  TTreeMaker::TTreeMaker(const char *outfile) : 
            SubsysReco("TTreeMaker")
            
    {  
        T = NULL;
        f = NULL;
        rc = NULL;
        se = NULL;
        cut = NULL;
        phg = NULL;
        _Trig_ptr = NULL;
        trk = NULL;
        emccont = NULL;
        ertout = NULL;
        header  = NULL;

        vtxout = NULL;
        d_peve = NULL;

        svxhitlist = NULL;
	svxcentraltrackssngl = NULL;
	svxseglist = NULL;

        bbcraw = NULL;
        bbccalib = NULL;
        bbcgeo = NULL;

        mctrk   = NULL;
        emcgeatrk = NULL;
        emctrk = NULL;
        emcgeaclus = NULL;
        emcclus = NULL;
        emcgeatower = NULL;

	for(int ii=0; ii<NSECT; ii++){ hist[ii] = new TProfile(Form("sector_%d",ii), Form("sector_%d",ii), 32, -0.5, 31.5);  }

        ncalls = -9999;
        runno = -9999;
        runselection = 15;
        systemselection = 0;
        bbczcut_val = 10;
        cent_cut = 0;
	zero_field = 0;
        
        mc_mode = 0;
        debug_mode = 1;
        is_ert = 0;

        trk_fill = 0;
        clr_fill = 0;
        svxHits_fill = 0;
        svxsegments_fill = 0;
        mctrk_fill = 0;
        mcclr_fill = 0;

        for(int i=0; i<narms; i++){

            dilep_xoffset[i] = -999; dilep_yoffset[i] = -999;
            dilep_par0_phi[i] = -999; dilep_par1_phi[i] = -999; dilep_par2_phi[i] = -999;

        }

        OutFileName = outfile;

        return;
    }

    TTreeMaker::~TTreeMaker()
    { 
        delete f;  
        delete cut;
        delete bbccalib;
        delete bbcgeo;
    }

    int TTreeMaker::Init(PHCompositeNode *topNode)
    {        
        se = Fun4AllServer::instance();

        f = new TFile(OutFileName.c_str(),"RECREATE");

        T = new TTree("T","Tree with my events");
        T->Branch("MyEvent",&event);

        rc = recoConsts::instance();

        mc_mode         = rc->get_IntFlag("RD_TO_MC", 0);
        runselection    = rc->get_IntFlag("RD_RUN_SELECTION", 0);
        systemselection = rc->get_IntFlag("RD_SYSTEM_SELECTION", 0);
        bbczcut_val     = rc->get_DoubleFlag("RD_BBCZCUT_VAL", 10);
        cent_cut        = rc->get_IntFlag("RD_CENTCUT", 0);
	zero_field      = rc->get_IntFlag("ZERO_FIELD", 0);
	
        trk_fill         = rc->get_IntFlag("FILL_TRKS", 0);
        clr_fill         = rc->get_IntFlag("FILL_CLRS", 0);
        svxHits_fill     = rc->get_IntFlag("FILL_SVXHITS", 0);
        svxsegments_fill = rc->get_IntFlag("FILL_SVXSEGMENTS", 0);
        mctrk_fill       = rc->get_IntFlag("FILL_MCTRK", 0);
        mcclr_fill       = rc->get_IntFlag("FILL_MCCLR", 0);

        std::cout<<"run "<<runselection<<" @ system ";
        if ( runselection==14 ) std::cout<<"Au+Au"<<std::endl;
        if ( runselection==15 && systemselection == 0) std::cout<<"p+p"<<std::endl;
	if ( runselection==15 && systemselection == 1) std::cout<<"p+Au"<<std::endl;
        if ( runselection==12 ) std::cout<<"Cu+Au"<<std::endl;

        std::cout<<"BBCZ cut value is "<<bbczcut_val<<"cm"<<std::endl;

        std::cout<<"Enable centrality cut? (discard event with invalid centrality) ";
        if ( cent_cut ) std::cout<<"Yes"<<std::endl; else std::cout<<"No"<<std::endl;

        debug_mode = rc->get_IntFlag("QA_DEBUG", 0);
        if(debug_mode) std::cout << "Debug mode on" << std::endl; else std::cout << "Debug mode off" << std::endl;

	if ( runselection==14 ) cut = new Run14AuAuCut();
        if ( runselection==15 ) cut = new Run15Cut();
        if ( runselection==12 ) cut = new Run12CuAuCut();


        if(trk_fill) std::cout << "Writing out PHCentralTracks" << std::endl;
        if(clr_fill) std::cout << "Writing out EMCalClusters" << std::endl;
        if(svxHits_fill) std::cout << "Writing out SvxHits" << std::endl;
        if(svxsegments_fill) std::cout << "Writing out SvxSegments" << std::endl;
        if(mctrk_fill) std::cout << "Writing out MC Tracks" << std::endl;
        if(mcclr_fill) std::cout << "Writing out MC Clusters" << std::endl;

        return 0;

    }

	int TTreeMaker::InitRun(PHCompositeNode *topNode)
	{
        T->Reset();

	    std::cout << "TTreeMaker::InitRun..." << std::endl; 
        std::cout<<"get run header info"<<std::endl;
        header = findNode::getClass<RunHeader>(topNode,"RunHeader");
        if( !header )
        {
            std::cout<<"can't find RunHeader"<<std::endl; 
            exit(1);
        }

        runno = header->get_RunNumber();
        std::cout<<"runno is "<<runno<<std::endl;

        for(int l=0; l<rungroups; l++){

            if(runno >= dilep_run_lo[l] && runno <= dilep_run_hi[l]){

                dilep_xoffset[0] = dilep_xoffset_east[l]; dilep_yoffset[0] = dilep_yoffset_east[l]; 
                dilep_par0_phi[0] = dilep_par0_phi_east[l]; dilep_par1_phi[0] = dilep_par1_phi_east[l]; dilep_par2_phi[0] = dilep_par2_phi_east[l]; 

                dilep_xoffset[1] = dilep_xoffset_west[l]; dilep_yoffset[1] = dilep_yoffset_west[l]; 
                dilep_par0_phi[1] = dilep_par0_phi_west[l]; dilep_par1_phi[1] = dilep_par1_phi_west[l]; dilep_par2_phi[1] = dilep_par2_phi_west[l]; 

            }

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

	int TTreeMaker::process_event(PHCompositeNode *topNode)
	{
		//real data
		ncalls++;

		if ((ncalls)%5000==0)
		{
			std::cout << "Event process = " << ncalls << std::endl;
		}

		//===================================================================
		//                          Check Nodes
		//=================================================================== 
		if ( GetNodes(topNode) == DISCARDEVENT ) { std::cout << "topNode not found" << std::endl; return DISCARDEVENT;}

		//===================================================================
		//                        ZDC coincidence
		//=================================================================== 

		float zdc1 = phg->getZdcEnergyN();
		float zdc2 = phg->getZdcEnergyS();
		float zdcz = phg->getZdcZVertex();
		bool isZDCOK = (zdc1>0 && zdc2>0 && zdcz > -9000);
		if ( mc_mode == 0 && (runselection == 14 || runselection == 12) && !isZDCOK ) {if(debug_mode) std::cout << "CHECK! ZDC" << std::endl; return DISCARDEVENT;}

		//===================================================================
		//               Check centrality for different triggers
		//=================================================================== 
		float bbcz = phg->getBbcZVertex();
		float percent = phg->getCentrality();

		if ( mc_mode == 1 || (runselection == 15 && systemselection == 0) ) assert(cent_cut==0);
		if ( cent_cut && mc_mode == 0 && (percent < 0 || percent > 93) ) {if(debug_mode) std::cout << "Check! centrality" << std::endl; return DISCARDEVENT;} // just a safeguard

		//===================================================================
		//                           Event Info
		//===================================================================
		if ( mc_mode == 0 && !trigger_selection() ) {if(debug_mode) std::cout << "CHECK! trigger" << std::endl; return DISCARDEVENT;}
		if ( mc_mode == 0 && fabs(bbcz)>bbczcut_val ) {if(debug_mode) std::cout << "CHECK! BBCz" << std::endl; return DISCARDEVENT;}

		if (mc_mode == 0 && (_Trig_ptr->get_lvl1_trigscaled_bit(7) || _Trig_ptr->get_lvl1_trigscaled_bit(8))) is_ert = 1;
		if (mc_mode == 0 && ((_Trig_ptr->get_lvl1_trigscaled_bit(3)) || (_Trig_ptr->get_lvl1_trigscaled_bit(4))) ) is_ert = 0;
 
		//===================================================================
		//                         set event variables
		//===================================================================

		if(debug_mode) std::cout << "Analysis event : " << ncalls << " with BBCz = " << bbcz << std::endl;

		set_event(topNode); 

		return 0;
	}

    void TTreeMaker::set_event(PHCompositeNode *topNode)
    {
      if(zero_field){ if(!(cut->applyEventCutZeroField(topNode))) return; }
      else{ if(!(cut->applyEventCut(topNode)))  return; }

        event.ClearEvent();

        float bbcq = phg->getBbcChargeN() + phg->getBbcChargeS();
        float bbcz = phg->getBbcZVertex();
        PHPoint precisevtx  = vtxout->get_Vertex();
	
        float precise_x = precisevtx.getX();
        float precise_y = precisevtx.getY();
        float precise_z = precisevtx.getZ();

        event.SetPreciseX(precise_x);
        event.SetPreciseY(precise_y);
        event.SetPreciseZ(precise_z);
        event.SetEvtNo(ncalls);
        event.SetRunNumber(runno);
        event.SetBBCcharge(bbcq);
        event.SetVtxZ(bbcz);
        event.SetCentrality(phg->getCentrality());
        event.SetBBCchargeN(phg->getBbcChargeN());
        event.SetBBCchargeS(phg->getBbcChargeS());
        event.SetBBCtimeN(phg->getBbcTimeN());
        event.SetBBCtimeS(phg->getBbcTimeS());
	

        if (mc_mode > 0 && mctrk_fill > 0) fill_mctrks_to_myevent(topNode); 
        if (mc_mode > 0 && mcclr_fill > 0) fill_mcclrs_to_myevent(topNode);

	if(trk_fill) fill_PHCentralTrks_to_myevent(topNode);
        if(clr_fill) fill_clusters_to_myevent(topNode);
	if(svxHits_fill) fill_SVXHits_to_myevent(topNode);
        if(svxsegments_fill) fill_SVXSegments_to_myevent(topNode);

        T->Fill();

        return;

    }

    void TTreeMaker::fill_PHCentralTrks_to_myevent(PHCompositeNode *topNode)
    {
        if (event.GetNtrack()!=0) return; // tracks already filled

        cut->Reset();

        if(debug_mode) std::cout << "Number of PHCentralTracks = " << trk->get_npart() << std::endl;

        for (int itrk_reco = 0; itrk_reco < int( trk->get_npart() ); ++itrk_reco){

	    if(!( trk->get_quality(itrk_reco) == 31 || trk->get_quality(itrk_reco) == 51 || trk->get_quality(itrk_reco) == 63)) continue;
	    if( fabs(trk->get_zed(itrk_reco)) >= 75 ) continue;
            if( !zero_field && sqrt(  pow(trk->get_px(itrk_reco), 2) + pow(trk->get_py(itrk_reco), 2) ) < 0.2 ) continue;
	    if( trk->get_emcid(itrk_reco) < 0 ) continue;

            MyTrack newTrack;

            newTrack.SetTrkId(itrk_reco);
            newTrack.SetTrkQuality(trk->get_quality(itrk_reco));
            newTrack.SetArm( trk->get_dcarm(itrk_reco) );
            newTrack.SetDCSide( trk->get_dcside(itrk_reco) );
            newTrack.SetSect( trk->get_sect(itrk_reco) );
	    newTrack.SetDisp(trk->get_disp(itrk_reco)) ;
	    newTrack.SetChi2Npe0((trk->get_chi2(itrk_reco)/trk->get_npe0(itrk_reco)));

	    if(!zero_field){

	      newTrack.SetPt( sqrt(trk->get_px(itrk_reco)*trk->get_px(itrk_reco) + trk->get_py(itrk_reco)*trk->get_py(itrk_reco)) );
	      newTrack.SetQ(trk->get_charge(itrk_reco) );

	    }

            newTrack.SetPhiDC( trk->get_phi(itrk_reco) );
            newTrack.SetPhi0( trk->get_phi0(itrk_reco) );
            newTrack.SetThe0( trk->get_the0(itrk_reco) );
            newTrack.SetZDC( trk->get_zed(itrk_reco) );
            newTrack.SetAlpha( trk->get_alpha(itrk_reco) );
            newTrack.SetEmcId( trk->get_emcid(itrk_reco) );
            newTrack.SetEcore( trk->get_ecore(itrk_reco) );
            newTrack.SetN0( trk->get_n0(itrk_reco) );
            newTrack.SetProb( trk->get_prob(itrk_reco) );
            newTrack.SetEmcdz( trk->get_emcdz(itrk_reco) );
            newTrack.SetEmcdphi( trk->get_emcdphi(itrk_reco) );
            newTrack.SetCrkphi( trk->get_center_phi(itrk_reco) );
            newTrack.SetCrkz( trk->get_center_z(itrk_reco) );

            newTrack.SetEmcTower( trk->get_sect(itrk_reco), trk->get_ysect(itrk_reco),trk->get_zsect(itrk_reco) );
            newTrack.SetTOFE( trk->get_ttof(itrk_reco) );
            newTrack.SetEmcTOF( trk->get_temc(itrk_reco)); 
	    

            if(mc_mode > 0){

	      newTrack.SetAlphaPrime( trk->get_alpha(itrk_reco) );
	      newTrack.SetPhi0Prime( trk->get_phi0(itrk_reco) );

	      if(!zero_field){

		        newTrack.SetPtPrime( sqrt(trk->get_px(itrk_reco)*trk->get_px(itrk_reco) + trk->get_py(itrk_reco)*trk->get_py(itrk_reco)) );   
			newTrack.SetQPrime( trk->get_charge(itrk_reco) );
	      }

            }

            else{

                double alpha_offset = -999; double phi_offset = -999; 

                if(trk->get_dcarm(itrk_reco) == 0){

                    alpha_offset = (dilep_xoffset[0]/220)*TMath::Sin( newTrack.GetPhiDC() ) + (dilep_yoffset[0]/220)*TMath::Cos( newTrack.GetPhiDC() );
                    phi_offset = dilep_par0_phi[0]*TMath::Sin( newTrack.GetPhi0() ) + dilep_par1_phi[0]*TMath::Cos( newTrack.GetPhi0() ) + dilep_par2_phi[0];

                }

                else {

                    alpha_offset = (dilep_xoffset[1]/220)*TMath::Sin( newTrack.GetPhiDC() ) + (dilep_yoffset[1]/220)*TMath::Cos( newTrack.GetPhiDC() );
                    phi_offset = dilep_par0_phi[1]*TMath::Sin( newTrack.GetPhi0() ) + dilep_par1_phi[1]*TMath::Cos( newTrack.GetPhi0() ) + dilep_par2_phi[1];

                }

		
                newTrack.SetAlphaPrime( newTrack.GetAlpha() - alpha_offset);
                if ( newTrack.GetArm() == 0 ){ newTrack.SetPhi0Prime( newTrack.GetPhi0() - phi_offset + res_rot_east);}
                else{ newTrack.SetPhi0Prime( newTrack.GetPhi0() - phi_offset + res_rot_west);}

                if(!zero_field){

                    newTrack.SetPtPrime( newTrack.GetPt() * fabs(newTrack.GetAlpha()/newTrack.GetAlphaPrime()));
                    if( (newTrack.GetAlpha() > 0 && newTrack.GetAlphaPrime() < 0) || (newTrack.GetAlpha() < 0 && newTrack.GetAlphaPrime() > 0) ){  newTrack.SetQPrime(-newTrack.GetCharge()); }
                    else{ newTrack.SetQPrime(newTrack.GetCharge()); }

                }

            }

            if(!zero_field){

                int val_ert = -999;
		        int ert_sm = -999;

                if(is_ert){
                    
                    ErtOut* ertout = findNode::getClass<ErtOut>(topNode, "ErtOut");
                    
                    if(!ertout){ val_ert = 0; } 
                
                    else {
                    
                        int _emcid = trk->get_emcid(itrk_reco);
			
                        emcClusterContent* emc = emccont->getCluster(_emcid);
                            
                        int _arm = emc->arm();
                        int _sector = emc->sector();
                            
                        int _ypos = emc->iypos();
                        int _zpos = emc->izpos();
                            
                        ert_sm = (_arm == 1 && _sector < 2)  ?  _ypos/12*8 + _zpos/12  :  _ypos/12*6 + _zpos/12;
                        
                        val_ert = 0;

                        if(_Trig_ptr->get_lvl1_trigscaled_bit(8) && ertout->get_ERTbit(2, _arm, _sector, ert_sm)) val_ert = val_ert + 10;
		

 
                    }
                }
		
                newTrack.SetisERT(val_ert);
		        newTrack.SetERTSM(ert_sm);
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


    void TTreeMaker::fill_SVXHits_to_myevent(PHCompositeNode *topnode)
    {
        if (event.GetNVTXhit()!=0) return; // hits already filled

        if(debug_mode) std::cout << "Number of SVXHits = " << svxhitlist->get_nClusters() << std::endl;

        for(int ihit = 0; ihit < svxhitlist->get_nClusters() ; ihit++){

            SvxCluster *svxhit = svxhitlist->get_Cluster(ihit);
	    
            if(svxhit==NULL) { std::cout << "cluster NULL : " << ihit << std::endl; continue;}

            MyVTXHit newHit;

            newHit.SetClustId(ihit);
            newHit.SetLayer(svxhit->get_layer());
            newHit.SetLadder(svxhit->get_ladder());
            newHit.SetSensor(svxhit->get_sensor());
            newHit.SetXHit(svxhit->get_xyz_global(0));
            newHit.SetYHit(svxhit->get_xyz_global(1));
            newHit.SetZHit(svxhit->get_xyz_global(2));
            event.AddVTXHit( newHit );

        }
    }

    void TTreeMaker::fill_SVXSegments_to_myevent(PHCompositeNode *topNode)
    {
        if (event.GetNVTXseg()!=0) return; // Segments already filled

        if(debug_mode) std::cout << "Number of SVXSegments = " << svxseglist->get_nSegments() << std::endl;

        for (int itrk_svx = 0; itrk_svx < int( svxseglist->get_nSegments() ); ++itrk_svx){
            
            SvxSegment* svxseg = svxseglist->get_segment(itrk_svx);

            int charge = 0;
            if(svxseg->IsPositive()) charge = 1;

            MyVTXSeg newSeg;

            newSeg.SetSegId(itrk_svx);
            newSeg.SetCharge(charge);
            newSeg.SetPx(svxseg->get3Momentum(0));
            newSeg.SetPy(svxseg->get3Momentum(1));
            newSeg.SetPz(svxseg->get3Momentum(2));

            event.AddVTXSeg( newSeg );
            
        }
    }



    void  TTreeMaker::fill_clusters_to_myevent(PHCompositeNode *topNode){

        if (event.GetNcluster()!=0) return; // clusters already filled

        if(debug_mode) std::cout << "Number of EMCalClusters = " << emccont->size() << std::endl;

        cut->Reset();

        for (int iclus = 0; iclus < int( emccont->size() ); iclus++){

            emcClusterContent* emc = emccont->getCluster(iclus);

            if ( cut->applyClusterCut(emc) ){

                MyCluster newCluster;

		int arm = emc->arm();
		int sector = emc->sector();
		int ypos = emc->iypos();
		int zpos = emc->izpos();
		int val_ert = -999;
		int ert_sm = -999;

		if(is_ert){

		  ert_sm = (arm == 1 && sector < 2)  ?  ypos/12*8 + zpos/12  :  ypos/12*6 + zpos/12;

		  if(ert_sm < 0) continue;

		  ErtOut* ertout = findNode::getClass<ErtOut>(topNode, "ErtOut");

		  val_ert = 0;
		  if(_Trig_ptr->get_lvl1_trigscaled_bit(8) && ertout->get_ERTbit(2, arm, sector, ert_sm)) val_ert = val_ert + 10;

		  newCluster.SetisERT(val_ert);
		  newCluster.SetERTSM(ert_sm);

		}

                sector = -999;
                emc->arm() == 1 ? sector = emc->sector() : sector = 7 - emc->sector(); 

		if(sector < 0) continue;

                newCluster.SetID( emc->id() );
                newCluster.SetX( emc->x() );
                newCluster.SetY( emc->y() );
                newCluster.SetZ( emc->z() );
                newCluster.SetEcore( emc->ecore() );
                newCluster.SetProb( emc->prob_photon() );
                newCluster.SetTof( emc->tof() );
                newCluster.SetChi2( emc->chi2() );
                newCluster.SetTower( sector, emc->iypos(), emc->izpos() );
		
                event.AddCluster( newCluster );

		if(is_ert && val_ert>0) hist[sector]->Fill(ert_sm, emc->ecore());

	        }
        }
    }


    void  TTreeMaker::fill_mctrks_to_myevent(PHCompositeNode *topNode){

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


    void  TTreeMaker::fill_mcclrs_to_myevent(PHCompositeNode *topNode){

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
                newCluster.SetEcore( assc_ecore );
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


    int TTreeMaker::associate_McSingleTrack_to_PHCentralTrack(int _itrk_reco){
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

	if(best_trk == -9999) return -9999;
        return mctrk->get_mctrackid(best_trk);
    }


    emcGeaTowerContent* TTreeMaker::associate_tower_to_track(emcGeaTrackContent* _emctrk)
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


    emcGeaClusterContent* TTreeMaker::associate_cluster_to_track(emcGeaTrackContent* _emctrk)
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


	int TTreeMaker::GetNodes(PHCompositeNode *topNode)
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


         svxhitlist = findNode::getClass<SvxClusterList>(topNode, "SvxClusterList");
         if( svxHits_fill > 0 && svxhitlist==NULL) { 

             std::cout << PHWHERE << " SvxClusterList node not found." << std::endl; 
             return DISCARDEVENT; 
         }

	    svxseglist = findNode::getClass<SvxSegmentList>(topNode,"SvxSegmentList");
	    if(svxseglist == NULL) { std::cout << "SvxSegmentList node not found." << std::endl; return DISCARDEVENT;
	    }
	
	    svxcentraltrackssngl = findNode::getClass<SvxCentralTrackList>( topNode, "SvxCentralTrackList");
	    if (!svxcentraltrackssngl) { std::cout << PHWHERE << " No SINGLE SvxCentralTrackList object found." << std::endl; return DISCARDEVENT;
	    }

        if ( mctrk_fill > 0 && mc_mode > 0) mctrk = findNode::getClass<McEvalSingleList>(topNode,"McSingle");
        if ( mctrk_fill > 0 && !mctrk){

            std::cout<<"can't find McSingle "<<std::endl;
            return 0;
        }

        if (mcclr_fill > 0 && mc_mode > 0){

            emcgeatrk = emcNodeHelper::getObject<emcGeaTrackContainer>("emcGeaTrackContainer", topNode);
            if ( mcclr_fill > 0 && !emcgeatrk){

                std::cout<<"can't find emcGeaTrackContainer"<<std::endl;
                return 0;
            }
            emcgeaclus = emcgeatrk->GetClusters();
            emcgeatower = emcgeatrk->GetTowers();
        }

		return EVENT_OK;        
	}

	bool TTreeMaker::trigger_selection()
	{
		int TRIGGERBIT = rc->get_IntFlag("TRIGGER_BIT", 4);
		int trigscaled_on = _Trig_ptr->get_lvl1_trigscaled_bit(TRIGGERBIT);

		if ( !trigscaled_on ) return false;

		return true;
	}

	int TTreeMaker::End(PHCompositeNode *topNode)
	{
        std::cout<<"creating trees"<<std::endl;

        //f = new TFile(OutFileName.c_str(),"RECREATE");

        f->cd();
        //T->CloneTree()->Write();
        T->Write();

	for(int ii = 0; ii < NSECT; ii++){  hist[ii]->Write(); }

	f->Write();
	f->Map();
        f->Close();

        std::cout<<"end of End"<<std::endl;
        return 0;
		
	}
}
    
