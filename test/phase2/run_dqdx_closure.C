// Carga highlandPD y corre dqdx_closure.C (con el entorno de highland y highlandPD cargado).
int run_dqdx_closure(const char* file, bool isData, Long64_t maxTrk = 20000, bool undoLocalE = false){
  gSystem->AddIncludePath(Form("-I%s/include", gSystem->Getenv("HIGHLANDPDPATH")));
  gSystem->AddIncludePath(Form("-I%s/include", gSystem->Getenv("HIGHLANDPATH")));
  if(gSystem->Load("libhighlandPD") < 0)return -1;
  TString dir = gSystem->DirName(gInterpreter->GetCurrentMacroName());
  gROOT->ProcessLine(Form(".L %s/dqdx_closure.C+", dir.Data()));
  return gROOT->ProcessLine(Form("dqdx_closure(\"%s\",%d,%lld,%d)", file, (int)isData, maxTrk, (int)undoLocalE));
}
