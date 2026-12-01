// Transporte de las K+ (1-dic-2026): ¿describe la tabla de secciones eficaces de K+ en Ar (pdSystematics/data/kaonArXS.txt,
// la de los pesos de transporte de muCandUtils::TrueKChain) la simulación? Para todas las K+ true con trayectoria, en el
// volumen activo y por intervalos de energía cinética: interacciones observadas (inelásticas: final con kaonplusInelastic;
// elásticas: puntos con hadElastic) frente a las esperadas, n_Ar sum sigma(T) dx de la tabla. Si el cociente es 1, los pesos
// s^n exp(-(s - 1) I) son coherentes con la simulación. Detalles en kaon_transport_check_minitrees_impl.C.
//
// Uso, con el entorno de highland y highlandPD cargado:
//   root -l -b -q 'test/phase2/kaon_transport_check_minitrees.C("lista.txt")'
int kaon_transport_check_minitrees(const char* input, Long64_t maxEntries = -1){
  gSystem->AddIncludePath(Form("-I%s/include", gSystem->Getenv("HIGHLANDPDPATH")));
  gSystem->AddIncludePath(Form("-I%s/include", gSystem->Getenv("HIGHLANDPATH")));
  gSystem->AddIncludePath(Form("-I%s/src/secondaryKaonAnalysis/src", gSystem->Getenv("HIGHLANDPDPATH")));
  if(gSystem->Load("libhighlandPD") < 0){ std::cerr << "No se puede cargar libhighlandPD" << std::endl; return -1; }
  TString dir = gSystem->DirName(gInterpreter->GetCurrentMacroName());
  gROOT->ProcessLine(Form(".L %s/kaon_transport_check_minitrees_impl.C+", dir.Data()));
  return gROOT->ProcessLine(Form("kaon_transport_check_minitrees_impl(\"%s\",%lld)", input, maxEntries));
}
