// Carga highlandPD y corre test_dEdxMCCorrection.C (con el entorno de highland y highlandPD cargado).
//   root -l -b -q 'test/phase2/run_test_dEdxMCCorrection.C("lista.txt", "salida.root")'
int run_test_dEdxMCCorrection(const char* list, const char* noSmear, Long64_t maxEv = 300){
  gSystem->AddIncludePath(Form("-I%s/include", gSystem->Getenv("HIGHLANDPDPATH")));
  gSystem->AddIncludePath(Form("-I%s/include", gSystem->Getenv("HIGHLANDPATH")));
  if(gSystem->Load("libhighlandPD") < 0)return -1;
  TString dir = gSystem->DirName(gInterpreter->GetCurrentMacroName());
  gROOT->ProcessLine(Form(".L %s/test_dEdxMCCorrection.C+", dir.Data()));
  return gROOT->ProcessLine(Form("test_dEdxMCCorrection(\"%s\",\"%s\",%lld)", list, noSmear, maxEv));
}
