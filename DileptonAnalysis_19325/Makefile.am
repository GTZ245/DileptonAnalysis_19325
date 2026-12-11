AUTOMAKE_OPTIONS = foreign

INCLUDES = -I$(includedir) -I$(OFFLINE_MAIN)/include -I$(ROOTSYS)/include

dist_pkgdata_DATA = \
Run14AuAuEmcalDeadMap.txt \
Run12CuAuEMCal_deadmap.txt \
SectorBySector.txt \
TowerByTower.txt \
WalkCorrection.txt \
BbcRecalConsts.txt \
field_map.root \
f_Run14AuAu_EP_phibin.txt

lib_LTLIBRARIES = \
libDileptonAnalysisEvent.la \
libDileptonAnalysisReco.la \
libDileptonAnalysiseventDisplay.la \
libDileptonAnalysisTTreeMaker.la \
libDileptonAnalysisTTreeMaker_noVTX.la 

noinst_HEADERS = \
MyEventLinkDef.h \
ReconstructionLinkDef.h \
MyCutLinkDef.h \
Run14AuAuCutLinkDef.h \
Run12CuAuCutLinkDef.h \
Run15CutLinkDef.h \
Run15Cut_noVTXLinkDef.h \
eventDisplayLinkDef.h \
TTreeMakerLinkDef.h \
TTreeMaker_noVTXLinkDef.h 

pkginclude_HEADERS = \
MyEvent.h \
Reconstruction.h \
MyCut.h \
dc_dead_map.h \
Run14AuAuCut.h \
Run15Cut.h \
Run15Cut_noVTX.h \
Run12CuAuCut.h \
eventDisplay.h \
TTreeMaker_noVTX.h \
TTreeMaker.h

libDileptonAnalysisEvent_la_SOURCES = \
MyEvent.C \
MyEvent_Dict.C

libDileptonAnalysisReco_la_SOURCES = \
Reconstruction.cpp \
Reconstruction_Dict.C

libDileptonAnalysiseventDisplay_la_SOURCES = \
MyCut_Dict.C \
Run14AuAuCut.C \
Run14AuAuCut_Dict.C \
Run15Cut.C \
Run15Cut_Dict.C \
eventDisplay.C \
RecalEMCalTOF.cc \
eventDisplay_Dict.C

libDileptonAnalysisTTreeMaker_la_SOURCES = \
MyCut_Dict.C \
Run14AuAuCut.C \
Run14AuAuCut_Dict.C \
Run15Cut.C \
Run15Cut_Dict.C \
Run12CuAuCut.C \
Run12CuAuCut_Dict.C \
RecalEMCalTOF.cc \
TTreeMaker.C \
TTreeMaker_Dict.C

libDileptonAnalysisTTreeMaker_noVTX_la_SOURCES = \
MyCut_Dict.C \
Run14AuAuCut.C \
Run14AuAuCut_Dict.C \
Run15Cut_noVTX.C \
Run15Cut_noVTX_Dict.C \
Run12CuAuCut.C \
Run12CuAuCut_Dict.C \
RecalEMCalTOF.cc \
TTreeMaker_noVTX.C \
TTreeMaker_noVTX_Dict.C 

libDileptonAnalysisEvent_la_LIBADD = \
$(ROOT_LIBS)

libDileptonAnalysiseventDisplay_la_LIBADD = \
-L$(libdir) \
-L$(OFFLINE_MAIN)/lib \
-lSubsysReco \
-luti \
-lHardpDST \
-lCNT \
-lcgl \
-lcteval \
-lpad \
-lemc \
-llpc \
-lTHmul \
-lboost_thread \
-lboost_date_time \
-lTOAD \
-lFROG \
-lfun4allfuncs \
-lreactionplane

libDileptonAnalysisTTreeMaker_la_LIBADD = \
-L$(libdir) \
-L$(OFFLINE_MAIN)/lib \
-lSubsysReco \
-luti \
-lHardpDST \
-lCNT \
-lcgl \
-lcteval \
-lpad \
-lemc \
-llpc \
-lTHmul \
-lboost_thread \
-lboost_date_time \
-lTOAD \
-lFROG \
-lfun4allfuncs \
-lreactionplane

libDileptonAnalysisTTreeMaker_noVTX_la_LIBADD = \
-L$(libdir) \
-L$(OFFLINE_MAIN)/lib \
-lSubsysReco \
-luti \
-lHardpDST \
-lCNT \
-lcgl \
-lcteval \
-lpad \
-lemc \
-llpc \
-lTHmul \
-lboost_thread \
-lboost_date_time \
-lTOAD \
-lFROG \
-lfun4allfuncs \
-lreactionplane

# Rule for generating CINT dictionaries from class headers.
MyEvent_Dict.C: \
  MyEvent.h \
  MyEventLinkDef.h 
	  rootcint -f $@ -c $(DEFAULT_INCLUDES) $(INCLUDES) $^

# Rule for generating CINT dictionaries from class headers.                                                                                                                                     
Reconstruction_Dict.C: \
  Reconstruction.h \
  ReconstructionLinkDef.h
	  rootcint -f $@ -c $(DEFAULT_INCLUDES) $(AM_CPPFLAGS) $^

# Rule for generating CINT dictionaries from class headers.
MyCut_Dict.C: \
  MyCut.h \
  MyCutLinkDef.h
	  rootcint -f $@ -c $(DEFAULT_INCLUDES) $(INCLUDES) $^

# Rule for generating CINT dictionaries from class headers.
Run14AuAuCut_Dict.C: \
  Run14AuAuCut.h \
  Run14AuAuCutLinkDef.h
	  rootcint -f $@ -c $(DEFAULT_INCLUDES) $(INCLUDES) $^

# Rule for generating CINT dictionaries from class headers.                                                                                                                                                
Run15Cut_Dict.C: \
  Run15Cut.h \
  Run15CutLinkDef.h
	  rootcint -f $@ -c $(DEFAULT_INCLUDES) $(INCLUDES) $^

# Rule for generating CINT dictionaries from class headers.                                                                                                                                        

Run15Cut_noVTX_Dict.C: \
  Run15Cut_noVTX.h \
  Run15Cut_noVTXLinkDef.h
	  rootcint -f $@ -c $(DEFAULT_INCLUDES) $(INCLUDES) $^


# Rule for generating CINT dictionaries from class headers.                                                                                                            
Run12CuAuCut_Dict.C: \
  Run12CuAuCut.h \
  Run12CuAuCutLinkDef.h
	  rootcint -f $@ -c $(DEFAULT_INCLUDES) $(INCLUDES) $^

# Rule for generating CINT dictionaries from class headers.
TTreeMaker_Dict.C: \
  TTreeMaker.h \
  RecalEMCalTOF.h \
  TTreeMakerLinkDef.h
	  rootcint -f $@ -c $(DEFAULT_INCLUDES) $(INCLUDES) $^

# Rule for generating CINT dictionaries from class headers.                                                                                                                                        

TTreeMaker_noVTX_Dict.C: \
  TTreeMaker_noVTX.h \
  RecalEMCalTOF.h \
  TTreeMaker_noVTXLinkDef.h
	  rootcint -f $@ -c $(DEFAULT_INCLUDES) $(INCLUDES) $^


# Rule for generating CINT dictionaries from class headers.
eventDisplay_Dict.C: \
  eventDisplay.h \
  RecalEMCalTOF.h \
  eventDisplayLinkDef.h
	  rootcint -f $@ -c $(DEFAULT_INCLUDES) $(INCLUDES) $^

clean-local:
	rm -f *Dict*
