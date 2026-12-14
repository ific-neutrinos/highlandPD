int run_truth_coverage(const char* list, double pStop = 0.05, int onlyBeam = 0, double rrMax = 1e9, double dNear = 3){
  gSystem->AddIncludePath(Form("-I%s/include", gSystem->Getenv("HIGHLANDPDPATH")));
  gSystem->AddIncludePath(Form("-I%s/include", gSystem->Getenv("HIGHLANDPATH")));
  if(gSystem->Load("libhighlandPD") < 0)return -1;
  TString dir = gSystem->DirName(gInterpreter->GetCurrentMacroName());
  gROOT->ProcessLine(Form(".L %s/truth_coverage.C+", dir.Data()));
  return gROOT->ProcessLine(Form("truth_coverage(\"%s\",%g,%d,%g,%g)", list, pStop, onlyBeam, rrMax, dNear));
}
