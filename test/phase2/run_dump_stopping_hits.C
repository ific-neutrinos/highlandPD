// Carga highlandPD y corre dump_stopping_hits.C (con el entorno de highland y highlandPD cargado).
//   root -l -b -q 'test/phase2/run_dump_stopping_hits.C("lista.txt", "salida.root")'
//   sample: 0 secundarios de la beam slice (protones), 1 cósmicos que paran con T0 (ancla de la MIP en carga), 3 la partícula
//   del haz (protones del haz de 1 GeV)
//   applyMCCorr (11-dic): dEdxMCCorrection en MC y dataChargeUnits en datos, como la d01j (por defecto)
//   dataScale (14-dic): tabla de la escala de la carga de datos por run y deriva (src/pdCorrections/data/dataChargeScale.dat)
//   applySCE / applyRecomb: SCE geométrico y recombinación de datos, como en la producción (por defecto, los dos)
int run_dump_stopping_hits(const char* list, const char* out, Long64_t maxEv = -1, bool applySCE = true, bool applyRecomb = true, int sample = 0, bool applyMCCorr = true, const char* dataScale = ""){
  gSystem->AddIncludePath(Form("-I%s/include", gSystem->Getenv("HIGHLANDPDPATH")));
  gSystem->AddIncludePath(Form("-I%s/include", gSystem->Getenv("HIGHLANDPATH")));
  if(gSystem->Load("libhighlandPD") < 0)return -1;
  TString dir = gSystem->DirName(gInterpreter->GetCurrentMacroName());
  gROOT->ProcessLine(Form(".L %s/dump_stopping_hits.C+", dir.Data()));
  return gROOT->ProcessLine(Form("dump_stopping_hits(\"%s\",\"%s\",%lld,%d,%d,%d,%d,\"%s\")", list, out, maxEv, (int)applySCE, (int)applyRecomb, sample, (int)applyMCCorr, dataScale));
}
