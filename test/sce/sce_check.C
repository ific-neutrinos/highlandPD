// Revisión del uso del SCE (4-dic-2026). Carga highlandPD y corre sce_check_impl.C.
//   root -l -b -q 'test/sce/sce_check.C("lista_datos.txt","lista_mc.txt")'
int sce_check(const char* dataList, const char* mcList, Long64_t maxEntries = -1){
  gSystem->AddIncludePath(Form("-I%s/include", gSystem->Getenv("HIGHLANDPDPATH")));
  gSystem->AddIncludePath(Form("-I%s/include", gSystem->Getenv("HIGHLANDPATH")));
  gSystem->AddIncludePath(Form("-I%s/test/phase2", gSystem->Getenv("HIGHLANDPDPATH")));
  if(gSystem->Load("libhighlandPD") < 0) return -1;
  TString dir = gSystem->DirName(gInterpreter->GetCurrentMacroName());
  gROOT->ProcessLine(Form(".L %s/sce_check_impl.C+", dir.Data()));
  return gROOT->ProcessLine(Form("sce_check_impl(\"%s\",\"%s\",%lld)", dataList, mcList, maxEntries));
}
