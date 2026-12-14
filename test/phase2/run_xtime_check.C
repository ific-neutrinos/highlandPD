int run_xtime_check(const char* list, Long64_t maxEv = 2000){
  gSystem->AddIncludePath(Form("-I%s/include", gSystem->Getenv("HIGHLANDPDPATH")));
  gSystem->AddIncludePath(Form("-I%s/include", gSystem->Getenv("HIGHLANDPATH")));
  if(gSystem->Load("libhighlandPD") < 0)return -1;
  TString dir = gSystem->DirName(gInterpreter->GetCurrentMacroName());
  gROOT->ProcessLine(Form(".L %s/xtime_check.C+", dir.Data()));
  return gROOT->ProcessLine(Form("xtime_check(\"%s\",%lld)", list, maxEv));
}
