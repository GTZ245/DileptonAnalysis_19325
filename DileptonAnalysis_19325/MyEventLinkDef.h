#ifdef __CINT__

#pragma link off all globals;
#pragma link off all classes;
#pragma link off all functions;

#pragma link C++ namespace DileptonAnalysis;
#pragma link C++ nestedclass;
#pragma link C++ nestedfunction;
#pragma link C++ nestedtypedef;

#pragma link C++ class DileptonAnalysis::MyEvent+;
#pragma link C++ class DileptonAnalysis::MyTrack+;
#pragma link C++ class DileptonAnalysis::MyVTXHit+;
#pragma link C++ class DileptonAnalysis::MyVTXSeg+;
#pragma link C++ class DileptonAnalysis::MyCluster+;
#pragma link C++ class DileptonAnalysis::McTrack+;
#pragma link C++ class DileptonAnalysis::McCluster+;
#pragma link C++ class DileptonAnalysis::MyPair+;

#pragma link C++ class std::vector<DileptonAnalysis::MyTrack>;
#pragma link C++ class std::vector<DileptonAnalysis::MyVTXHit>;
#pragma link C++ class std::vector<DileptonAnalysis::MyVTXSeg>;
#pragma link C++ class std::vector<DileptonAnalysis::MyCluster>;
#pragma link C++ class std::vector<DileptonAnalysis::McTrack>;
#pragma link C++ class std::vector<DileptonAnalysis::McCluster>;
#pragma link C++ class std::vector<DileptonAnalysis::MyPair>;

#endif /* __CINT__ */
