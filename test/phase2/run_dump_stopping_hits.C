// Carga highlandPD y corre dump_stopping_hits.C (con el entorno de highland y highlandPD cargado).
//   root -l -b -q 'test/phase2/run_dump_stopping_hits.C("lista.txt", "salida.root")'
int run_dump_stopping_hits(const char* list, const char* out, Long64_t maxEv = -1){
  gSystem->AddIncludePath(Form("-I%s/include", gSystem->Getenv("HIGHLANDPDPATH")));
  gSystem->AddIncludePath(Form("-I%s/include", gSystem->Getenv("HIGHLANDPATH")));
  if(gSystem->Load("libhighlandPD") < 0)return -1;
  TString dir = gSystem->DirName(gInterpreter->GetCurrentMacroName());
  gROOT->ProcessLine(Form(".L %s/dump_stopping_hits.C+", dir.Data()));
  return gROOT->ProcessLine(Form("dump_stopping_hits(\"%s\",\"%s\",%lld)", list, out, maxEv));
}
