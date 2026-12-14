int run_truth_gate(const char* list, double pStop = 0.2, double dSat = 5){
  gSystem->AddIncludePath(Form("-I%s/include", gSystem->Getenv("HIGHLANDPDPATH")));
  gSystem->AddIncludePath(Form("-I%s/include", gSystem->Getenv("HIGHLANDPATH")));
  if(gSystem->Load("libhighlandPD") < 0)return -1;
  TString dir = gSystem->DirName(gInterpreter->GetCurrentMacroName());
  gROOT->ProcessLine(Form(".L %s/truth_gate.C+", dir.Data()));
  return gROOT->ProcessLine(Form("truth_gate(\"%s\",%g,%g)", list, pStop, dSat));
}
