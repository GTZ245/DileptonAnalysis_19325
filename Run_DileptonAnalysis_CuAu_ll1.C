void Run_DileptonAnalysis_CuAu_ll1(const char *outFile = "dummy.root")
{
    gSystem->Setenv("ODBCINI","/opt/phenix/core/etc/odbc.ini.test");
    gSystem->Load("librecal.so"); 
    gSystem->Load("libsvx.so");
    gSystem->Load("libDileptonAnalysisEvent.so");
    //gSystem->Load("libDileptonAnalysisTTreeMaker.so");
    gSystem->Load("libDileptonAnalysisTTreeMaker_noVTX.so");
    // gSystem->Load("libDileptonAnalysiseventDisplay.so");
    gSystem->Load("libTOAD");
    
    Fun4AllServer *se = Fun4AllServer::instance();
    se->Verbosity(0);

    /*
    SvxERecal* recal = new SvxERecal();
    recal->set_redotracking(true);
    se->registerSubsystem(recal);

    SvxCentralTrackReco* svxcentraltrack = new SvxCentralTrackReco();
    svxcentraltrack->setVertexFlag(3);
    se->registerSubsystem(svxcentraltrack);
    */
    /*
    TOAD toad_loader("PhotonConversionAnalysis");
    toad_loader.SetVerbosity(4);
    string lookupfile_location = toad_loader.location("lookup_3D_one_phi.root");
    */

    //RC flags
    recoConsts *reco_consts =  recoConsts::instance();
    reco_consts->set_IntFlag("RD_TO_MC", 0);
    reco_consts->set_IntFlag("TRIGGER_BIT", 1);
    reco_consts->set_IntFlag("RD_RUN_SELECTION", 12);
    reco_consts->set_IntFlag("RD_SYSTEM_SELECTION", 0);
    reco_consts->set_DoubleFlag("RD_BBCZCUT_VAL", 30);
    reco_consts->set_IntFlag("QA_DEBUG", 0);
    reco_consts->set_IntFlag("RD_CENTCUT", 0);

    reco_consts->set_IntFlag("EMCGEOFLAG", 1);

    reco_consts->set_IntFlag("FILL_TRKS", 0);
    reco_consts->set_IntFlag("FILL_CLRS", 1);
    reco_consts->set_IntFlag("FILL_SVXHITS", 0);
    reco_consts->set_IntFlag("FILL_SVXSEGS", 0);
    reco_consts->set_IntFlag("FILL_SVXTRKS", 0);
    reco_consts->set_IntFlag("FILL_MCTRK", 0);
    reco_consts->set_IntFlag("FILL_MCCLR", 0);
    
   
    //  Reconstruction Modules...    
    //se->registerSubsystem( new RecalEMCalTOF() );
    se->registerSubsystem( new DileptonAnalysis::TTreeMaker_noVTX(outFile));
    //se->registerSubsystem( new DileptonAnalysis::eventDisplay(outFile));
}
void InputData(vector<string> &indata)
{
  indata.push_back("CNT");
  //indata.push_back("DST_SVX");
  indata.push_back("DST_EVE");
  return;
}
