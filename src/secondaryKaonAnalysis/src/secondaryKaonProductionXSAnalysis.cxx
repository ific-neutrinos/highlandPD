#include "secondaryKaonProductionXSAnalysis.hxx"
#include "secondaryKaonProductionXSSelection.hxx"
#include "Parameters.hxx"
#include "CategoriesUtils.hxx"
#include "BasicUtils.hxx"
#include "pdAnalysisUtils.hxx"
#include "baseToyMaker.hxx"
#include "pdDataClasses.hxx"
#include "kaonAnalysisUtils.hxx"
#include "muCandidateUtils.hxx"
#include "KaonProductionModels.hxx"
#include "TSystem.h"
#include <algorithm>

#include "HighlandMiniTreeConverter.hxx"
#include "PDSPAnalyzerTreeConverter.hxx"

#include "RecombinationVariation.hxx"
#include "dEdxVariation.hxx"
#include "BeamPartIdEffWeight.hxx"
#include "BrokenTrackWeight.hxx"
#include "SCEGeometricVariation.hxx"
#include "BeamMomentumWeight.hxx"
#include "BeamCompositionWeight.hxx"
#include "ProtonBackgroundWeight.hxx"

#include "ParticlePositionSCECorrection.hxx"
#include "pdServiceManager.hxx"
#include "SpaceCharge.hxx"
#include "dEdxMCCorrection.hxx"
#include "RecombinationDataCorrection.hxx"
#include "pdDataFiles.hxx"

//********************************************************************
secondaryKaonProductionXSAnalysis::secondaryKaonProductionXSAnalysis(AnalysisAlgorithm* ana) : baseAnalysis(ana) {
//********************************************************************

}

namespace {
  // Commit de highlandPD ($HIGHLANDPDPATH), con "+cambios" si hay ficheros seguidos por git modificados sin commitear
  std::string HighlandPDVersion(){
    const char* path = gSystem->Getenv("HIGHLANDPDPATH");
    if(!path)return "desconocida";
    TString hash = gSystem->GetFromPipe(Form("git -C %s rev-parse --short HEAD 2>/dev/null", path));
    if(hash.IsNull())return "desconocida";
    TString dirty = gSystem->GetFromPipe(Form("git -C %s status --porcelain --untracked-files=no 2>/dev/null | head -1", path));
    return std::string(hash.Data()) + (dirty.IsNull() ? "" : "+cambios");
  }
}

//********************************************************************
void secondaryKaonProductionXSAnalysis::FillConfigTree(){
//********************************************************************

  output().AddVar(OutputManager::config, highlandpd_version, "highlandpd_version", "C", "commit de highlandPD con el que se corrió");
  output().FillVar(highlandpd_version, HighlandPDVersion());
}

//********************************************************************
bool secondaryKaonProductionXSAnalysis::Initialize(){
//********************************************************************

  std::cout << "secondaryKaonProductionXSAnalysis: highlandPD " << HighlandPDVersion() << std::endl;

  // Initialize the baseAnalysis (highland/src/highland2/baseAnalysis)
  if(!baseAnalysis::Initialize()) return false;

  // Minimum accum cut level (how many cuts should be passed) to save event into the output tree
  SetMinAccumCutLevelToSave(ND::params().GetParameterI("secondaryKaonAnalysis.xsAnalysis.MinAccumLevelToSave"));

  _FillBeamInstrumentationInfo   = ND::params().GetParameterI("secondaryKaonAnalysis.xsAnalysis.FillBeamInstrumentationInfo");
  _FillBeamParticleInfo          = ND::params().GetParameterI("secondaryKaonAnalysis.xsAnalysis.FillBeamParticleInfo");
  _FillBeamParticleHitsInfo      = ND::params().GetParameterI("secondaryKaonAnalysis.xsAnalysis.FillBeamParticleHitsInfo");
  _FillBeamParticleDaughtersInfo = ND::params().GetParameterI("secondaryKaonAnalysis.xsAnalysis.FillBeamParticleDaughtersInfo");

  _ApplydQdxSystematic = ND::params().GetParameterI("secondaryKaonAnalysis.xsAnalysis.ApplydQdxSystematic");
  _ApplyRecombinationSystematic = ND::params().GetParameterI("secondaryKaonAnalysis.xsAnalysis.ApplyRecombinationSystematic");
  _ApplySCESystematic = ND::params().GetParameterI("secondaryKaonAnalysis.xsAnalysis.ApplySCESystematic");
  _ApplyBrokenTracksSystematic = ND::params().GetParameterI("secondaryKaonAnalysis.xsAnalysis.ApplyBrokenTracksSystematic");
  _ApplyBeamPIDEfficiencySystematic = ND::params().GetParameterI("secondaryKaonAnalysis.xsAnalysis.ApplyBeamPIDEfficiencySystematic");
  _ApplyBeamPartWeightSystematic = ND::params().GetParameterI("secondaryKaonAnalysis.xsAnalysis.ApplyBeamPartWeightSystematic");
  _ApplyBeamMomWeightSystematic = ND::params().GetParameterI("secondaryKaonAnalysis.xsAnalysis.ApplyBeamMomWeightSystematic");
  _beamWeightsAllEvents = _ApplyBeamPIDEfficiencySystematic || _ApplyBeamPartWeightSystematic || _ApplyBeamMomWeightSystematic;
  _ApplyProtonBackgroundWeightSystematic = ND::params().GetParameterI("secondaryKaonAnalysis.xsAnalysis.ApplyProtonBackgroundWeightSystematic");

  _ApplySCECorrection = ND::params().GetParameterI("secondaryKaonAnalysis.xsAnalysis.ApplySCECorrection");
  _ApplydEdxCorrection = ND::params().GetParameterI("secondaryKaonAnalysis.xsAnalysis.ApplydEdxCorrection");
  _ApplyRecombinationCorrection = ND::params().GetParameterI("secondaryKaonAnalysis.xsAnalysis.ApplyRecombinationCorrection");
  _ApplyDataChargeScale = ND::params().GetParameterI("secondaryKaonAnalysis.xsAnalysis.ApplyDataChargeScale");

  // Categories for color drawing
  if(_FillBeamParticleInfo){
    anaUtils::AddStandardCategories();        // primario de la beam slice
    kaonAnaUtils::AddBeamParticleReducedCategory();
    kaonAnaUtils::AddBeamParticleOriginCategory();
  }
  if(_FillBeamInstrumentationInfo)
    anaUtils::AddStandardCategories("beam");  // partícula de la instrumentación del haz
  if(_FillBeamParticleDaughtersInfo)
    anaUtils::AddStandardObjectCategories("dau", standardPDTree::seltrk_ndau, "seltrk_ndau", 1);

  // candidatos a mu: categorías estándar (candparticle, ...) y la propia (candmu)
  anaUtils::AddStandardObjectCategories("cand", ncand, "ncand", 1);
  {
    // signal muons en capas excluyentes (cada candidato un solo código): A; B que no es A; C que no es B.
    // La señal de cada medida es una unión de capas: A = {1}, B = {1, 2}, C = {1, 2, 3}
    std::string types[] = {"signal A", "signal B (not A)", "signal C (not B)",
                           "#pi^{#pm}", "p", "cosmic #mu", "e, #gamma", NAMEOTHER, NAMENOTRUTH};
    int codes[]          = {1, 2, 3, 211, 2212, 13, 11, CATOTHER, CATNOTRUTH};
    int colors[]         = {2, 46, 28, 4, 8, 7, 5, COLOTHER, COLNOTRUTH};
    const int N = sizeof(types)/sizeof(types[0]);
    std::reverse(types, types + N); std::reverse(codes, codes + N); std::reverse(colors, colors + N);
    anaUtils::_categ->AddObjectCategory("candmu", ncand, "ncand", N, types, codes, colors, 1, -(Int_t)secondaryKaonProductionXSAnalysisConstants::NMAXMUCANDIDATES);
  }
  // una categoría por medida (señal en capas: C cualquier signal muon, B de la cascada del haz que dispara, A de la
  // primera interacción): 1 señal de la medida, 2 signal muon de otro origen, y el fondo como en candmu
  {
    const char* sigName[3] = {"candsigC", "candsigB", "candsigA"};
    const char* sigLabel[3] = {"signal C", "signal B", "signal A"};   // en inglés: van a las figuras de la nota
    for(int m = 0; m < 3; m++){
      std::string types[] = {sigLabel[m], "#mu from K^{+} (other origin)", "#pi^{#pm}", "p", "cosmic #mu", "e, #gamma", NAMEOTHER, NAMENOTRUTH};
      int codes[]          = {1, 2, 211, 2212, 13, 11, CATOTHER, CATNOTRUTH};
      int colors[]         = {2, 28, 4, 8, 7, 5, COLOTHER, COLNOTRUTH};
      const int N = sizeof(types)/sizeof(types[0]);
      std::reverse(types, types + N); std::reverse(codes, codes + N); std::reverse(colors, colors + N);
      anaUtils::_categ->AddObjectCategory(sigName[m], ncand, "ncand", N, types, codes, colors, 1, -(Int_t)secondaryKaonProductionXSAnalysisConstants::NMAXMUCANDIDATES);
    }
  }

  return true;
}

//********************************************************************
void secondaryKaonProductionXSAnalysis::DefineInputConverters(){
//********************************************************************

  // add a single converter (a copy of the one in highland/baseAnalysis)
  input().AddConverter("minitree",         new HighlandMiniTreeConverter("highlandana/MiniTree"));
  input().AddConverter("minitreefiltered", new HighlandMiniTreeConverter("MiniTree"));
  input().AddConverter("PDSPAnalyzerTree", new PDSPAnalyzerTreeConverter());
}

//********************************************************************
void secondaryKaonProductionXSAnalysis::DefineSelections(){
//********************************************************************

  sel().AddSelection("XS", "kaon XS selection", new secondaryKaonProductionXSSelection(false));
}

//********************************************************************
void secondaryKaonProductionXSAnalysis::DefineCorrections(){
//********************************************************************

  baseAnalysis::DefineCorrections();
  if(_ApplySCECorrection)
    corr().AddCorrection(0, "sce geometric correction"      , new ParticlePositionSCECorrection());
  if(_ApplydEdxCorrection)
    corr().AddCorrection(1, "dEdx MC correction"            , new dEdxMCCorrection());
  if(_ApplyRecombinationCorrection)
    corr().AddCorrection(2, "Recombination data correction" , new RecombinationDataCorrection(true, _ApplyDataChargeScale ? pd::DataDir("pdCorrections") + "/dataChargeScale.dat" : ""));
}

//********************************************************************
void secondaryKaonProductionXSAnalysis::DefineSystematics(){
//********************************************************************

  // Some systematics are defined in baseAnalysis (highland/src/highland2/baseAnalysis)
  baseAnalysis::DefineSystematics();

  if(_ApplySCESystematic)
    evar().AddEventVariation(kSCEGeometric     ,"SCE variation",           new SCEGeometricVariation());
  if(_ApplydQdxSystematic)
    evar().AddEventVariation(kdEdxVariation  ,"dEdx variation",          new dEdxVariation());
  if(_ApplyRecombinationSystematic)
    evar().AddEventVariation(kRecombination    ,"Recombination variation", new RecombinationVariation());
  if(_ApplyBrokenTracksSystematic)
    eweight().AddEventWeight(kBrokenTracks     ,"Broken track weight",     new BrokenTrackWeight());
  if(_ApplyBeamPIDEfficiencySystematic)				          
    eweight().AddEventWeight(kBeamPIDEfficiency,"Beam PID efficiency",     new BeamPartIdEffWeight("BeamPartIdEffWeight_d01"));
  if(_ApplyBeamMomWeightSystematic)				          
    eweight().AddEventWeight(kBeamMomWeight    ,"Beam momentum weight",    new BeamMomentumWeight("BeamMomentum_d01"));   // 15-dic: p_BI/p_nom datos/MC (sustituye a NominalBeamMomWeight, normalización global)
  if(_ApplyBeamPartWeightSystematic)
    eweight().AddEventWeight(kBeamPartWeight   ,"Beam Particle Weight",    new BeamCompositionWeight("beamComp_d01"));   // 15-dic: por especie y periodo
  if(_ApplyProtonBackgroundWeightSystematic)
    eweight().AddEventWeight(kProtonBackgroundWeight   ,"ProtonBackground Weight",    new ProtonBackgroundWeight());
}

//********************************************************************
void secondaryKaonProductionXSAnalysis::DefineConfigurations(){
//********************************************************************

  // Some configurations are defined in baseAnalysis (highland/src/highland2/baseAnalysis)
  baseAnalysis::DefineConfigurations();
  // Sin variaciones (solo pesos) la selección no cambia entre toys: no rehacerla (15-dic-2026)
  if(SelectionBase* sb = sel().GetSelection("XS"))
    static_cast<secondaryKaonProductionXSSelection*>(sb)->SetRedoForToys(evar().GetNEventVariations() > 0);
  // Enable all variation systematics in the all_syst configuration (created in baseAnalysis)
  if(_enableAllSystConfig){
    if(_ApplySCESystematic)
      conf().EnableEventVariation(kSCEGeometric,all_syst);
    if(_ApplydQdxSystematic)
      conf().EnableEventVariation(kdEdxVariation,all_syst);
    if(_ApplyRecombinationSystematic)
      conf().EnableEventVariation(kRecombination,all_syst);
    if(_ApplyBrokenTracksSystematic)
      conf().EnableEventWeight(kBrokenTracks,all_syst);
    if(_ApplyBeamPIDEfficiencySystematic)
      conf().EnableEventWeight(kBeamPIDEfficiency,all_syst);
    if(_ApplyBeamPartWeightSystematic)
      conf().EnableEventWeight(kBeamPartWeight,all_syst);
    if(_ApplyBeamMomWeightSystematic)
      conf().EnableEventWeight(kBeamMomWeight,all_syst);
    if(_ApplyProtonBackgroundWeightSystematic)
      conf().EnableEventWeight(kProtonBackgroundWeight,all_syst);
  }
}

//********************************************************************
void secondaryKaonProductionXSAnalysis::DefineMicroTrees(bool addBase){
//********************************************************************

  // Variables from baseAnalysis (run, event, ...)   (highland/src/highland2/baseAnalysis)
  if (addBase) baseAnalysis::DefineMicroTrees(addBase);

  // Add standard sets of variables for ProtoDUNE analysis  (those methods are in highlandPD/src/pdUtils/standardPDTree.cxx)
  standardPDTree::AddStandardVariables_EventInfo(output());
  if(_beamWeightsAllEvents){
    AddToyVarVF(output(), beamw_corr, "pesos del haz, valor central (0 identificación, 1 composición, 2 momento)", 3);
    AddToyVarVF(output(), beamw_syst, "pesos del haz con la variación del toy (0 identificación, 1 composición, 2 momento)", 3);
  }
  if(_FillBeamInstrumentationInfo){
    standardPDTree::AddStandardVariables_BeamInstrumentationReco(output());
    standardPDTree::AddStandardVariables_BeamInstrumentationTrue(output());
  }
  if(_FillBeamParticleInfo){
    standardPDTree::AddStandardVariables_BeamParticleTrue(output());
    standardPDTree::AddStandardVariables_BeamParticleReco(output());
    if(_FillBeamParticleHitsInfo)
      standardPDTree::AddStandardVariables_BeamParticleHitsReco(output());
    if(_FillBeamParticleDaughtersInfo){
      standardPDTree::AddStandardVariables_BeamParticleDaughtersTrue(output(),20);
      standardPDTree::AddStandardVariables_BeamParticleDaughtersReco(output(),20);
    }
  }

  // -------- evento --------
  AddVarI  (output(), fulldump,       "MC: volcado completo (evento con un K+ secundario)");
  AddVarFixVI(output(), sel_fitlevel,  "por rama: cand_level de la muestra del ajuste de B (todos los cortes menos la ventana)", 2);
  AddVarFixVI(output(), sel_countlevel, "por rama: cand_level con todos los cortes (ventana incluida)", 2);
  // pesos de producción de K+ por modelo (KaonProductionModels; 1 si no hay tablas o en datos)
  AddVarFixVF(output(), kmodel_w, Form("peso de producción de K+ del evento por modelo (producto sobre sus K+ producidas; nominal %s; modelos %s)",
                                       KaonProductionModels::Instance().Nominal().c_str(), KaonProductionModels::Instance().ModelList().c_str()), KaonProductionModels::kMaxModels);
  AddVarI  (output(), hasslice,       "hay beam slice");
  AddVarI  (output(), hasvertex,      "hay vértice (final del primario de la beam slice)");
  // calidad del haz con el inicio del primario corregido por SCE (26-nov): la selección sigue sin correcciones, así que
  // se corrige solo una copia del primario para este corte (pdAnaUtils::GetBeamQuality, con los parámetros de pdUtils)
  AddVarI  (output(), beam_quality_sce, "calidad del haz con el inicio del primario corregido por SCE (1 pasa, 0 no, -1 sin primario o sin BI)");
  AddVar3VF(output(), beam_start_sce,   "inicio del primario de la beam slice corregido por SCE (cm)");
  AddVarF  (output(), beam_cos_bi,      "cos entre la dirección inicial del primario corregida por SCE y la del BI");
  // direcciones por componente (4-dic), para el corte de ángulo normalizado a cada muestra (media y anchura de cada
  // componente, como la posición): la del primario corregida por SCE y la de la instrumentación del haz
  AddVar3VF(output(), beam_dir_sce,     "dirección inicial del primario de la beam slice corregida por SCE");
  AddVar3VF(output(), beam_dir_bi,      "dirección de la traza de la instrumentación del haz (BI, DirectionEnd)");
  // instrumentación del haz que ya traen los minitrees d01 (AnaBeamPD) y no llegaba al microtree (4-dic): para datos/MC del
  // haz (paso 2) y la identificación de partículas con TOF y Cherenkov. -9999 sin instrumentación
  AddVarI    (output(), beam_trigger,       "palabra del trigger de tiempo (BeamTrigger)");
  AddVarF    (output(), beam_tof,           "tiempo de vuelo entre los contadores TOF (ns)");
  AddVarFixVI(output(), beam_ckov_status,   "estado del trigger de los dos Cherenkov", 2);
  AddVarFixVF(output(), beam_ckov_time,     "tiempo de los dos Cherenkov", 2);
  AddVarFixVF(output(), beam_ckov_pressure, "presión de los dos Cherenkov", 2);
  AddVarD    (output(), beam_tracktime,     "tiempo del trigger del haz (s)");
  AddVarFixVI(output(), beam_nfibers,       "fibras activas en los tres monitores de perfil del espectrómetro", 3);
  AddVarI    (output(), beam_nmomenta,      "número de momentos reconstruidos por la instrumentación");
  // alcance del haz (27-nov): primario empalmado a través de los huecos entre APAs (muCandUtils::BeamReach), para separar
  // mu+ (cruzan el TPC) de pi+ (interaccionan) en el grupo e/mu/pi (denominador de la medida B)
  AddVar3VF(output(), beam_reach,       "final del primario de la beam slice empalmado con los trozos colineales que lo continúan (cm, con SCE)");
  AddVarI  (output(), beam_reach_n,     "trozos empalmados al primario (-1 sin primario)");
  // interacción del haz a lo largo de su traza (27-nov, medida A; muCandUtils::BeamInteraction, como skim_survivor_reco.C)
  AddVarF  (output(), beam_kinkmax,     "primario: codo máximo a lo largo de la traza (grados; direcciones de 10 cm de hits a cada lado)");
  AddVarF  (output(), beam_kinkmax_s,   "primario: distancia desde el inicio del codo máximo (cm)");
  AddVarF  (output(), beam_kinkmax_z,   "primario: z del codo máximo (cm, con SCE)");
  AddVarF  (output(), beam_peakmax,     "primario: dE/dx máximo a lo largo de la traza (MeV/cm)");
  AddVarF  (output(), beam_peakmax_s,   "primario: distancia desde el inicio del dE/dx máximo (cm)");
  AddVarF  (output(), beam_int_s,       "primario: primer punto con codo > 1 grado y dE/dx máximo a < 2 cm > 15 MeV/cm: distancia desde el inicio (cm; -1 si no hay)");
  AddVarF  (output(), beam_int_z,       "primario: z de ese punto (cm, con SCE)");
  AddVarF  (output(), beam_int_kink,    "primario: codo en ese punto (grados)");
  AddVarF  (output(), beam_int_dedx,    "primario: dE/dx máximo en ese punto (MeV/cm)");
  AddVarI  (output(), beam_nhits,       "primario: hits de calorimetría usados");
  AddVar3VF(output(), vertex,         "vértice (cm, con SCE)");
  AddVarI  (output(), nmucand_presel, "candidatos antes de la preselección geométrica del módulo");
  AddVarI  (output(), nmucand,        "candidatos (puede ser mayor que ncand si se pasa del máximo)");
  AddVarI  (output(), beam_species,     "especie del haz según la instrumentación: 0 e/mu/pi, 1 K, 2 p, 3 ambigua, -1 sin información (en MC siempre 2: sin emulación de los Cherenkov)");
  AddVarI  (output(), beam_truespecies, "MC: especie true del haz agrupada igual (0 e/mu/pi, 1 K, 2 p, -1 otra)");
  AddVarI  (output(), hastruevertex,  "MC: hay vértice perfecto (hits de la partícula true del haz)");
  AddVar3VF(output(), truevertex,     "MC: vértice perfecto, último hit del haz true a lo largo del eje (cm, sistema de la reco)");

  // -------- candidatos (contador ncand) --------
  const UInt_t N = secondaryKaonProductionXSAnalysisConstants::NMAXMUCANDIDATES;
  AddVarMaxSizeVI (output(), cand_pop,           "población: 0 en la beam slice, 1 fuera",                       ncand, N);
  AddVarMaxSizeVI (output(), cand_level,         "cortes de la cadena de su población que pasa seguidos",        ncand, N);
  AddVarMaxSizeVI (output(), cand_isshower,      "sin traza (longitud de la traza forzada)",                     ncand, N);
  AddVarMaxSizeVI (output(), cand_savemode,      "cómo lo guardaría el módulo en un evento normal (2 completo, 1 resumen; en los eventos con volcado, emulado)", ncand, N);
  AddVarMaxSizeVI (output(), cand_complete,      "con hits (no en resumen)",                                     ncand, N);
  AddVarMaxSizeVI (output(), cand_isprimary,     "es el primario de Pandora",                                    ncand, N);
  AddVarMaxSizeVI (output(), cand_ndau,          "hijas de Pandora",                                             ncand, N);
  AddVarMaxSizeVF (output(), cand_length,        "longitud (cm)",                                                ncand, N);
  AddVarMaxSizeVF (output(), cand_prange,        "p de rango, hipótesis mu (MeV/c)",                             ncand, N);
  AddVarMaxSizeVF (output(), cand_chi2mu,        "chi2/ndf de mu con la parada en el extremo de mayor dE/dx",    ncand, N);
  AddVarMaxSizeVF (output(), cand_chi2mu_other,  "chi2/ndf de mu con la orientación contraria",                  ncand, N);
  AddVarMaxSizeVF (output(), cand_chi2mu_min,    "chi2/ndf de mu, el mejor de las dos orientaciones",            ncand, N);
  AddVarMaxSizeVF (output(), cand_chi2mu_trim,   "chi2/ndf de mu recortando 0-10 cm de la parada, el mejor (muCandUtils::Chi2BestTrim)", ncand, N);
  AddVarMaxSizeVF (output(), cand_chi2mu_trimcm, "recorte de cand_chi2mu_trim (cm)",                             ncand, N);
  AddVarMaxSizeVF (output(), cand_chi2mu_trimboth, "como cand_chi2mu_trim, el mejor de las dos orientaciones",   ncand, N);
  AddVarMaxSizeVF (output(), cand_michel_own,    "CNN Michel media de los hits propios a < 5 cm de la parada",  ncand, N);
  AddVarMaxSizeVI (output(), cand_nmichel_own,   "hits propios con CNN Michel > 0,5 a < 5 cm de la parada",     ncand, N);
  AddVarMaxSizeVF (output(), cand_chi2p,         "chi2/ndf de protón, misma orientación",                        ncand, N);
  AddVarMaxSizeVF (output(), cand_dedx_stop,     "dE/dx medio en los 5 cm de la parada (MeV/cm)",                ncand, N);
  AddVarMaxSizeVF (output(), cand_dedx_start,    "dE/dx medio en los 5 cm del inicio (MeV/cm)",                  ncand, N);
  AddVarMaxSizeVF (output(), cand_faces_stop,    "distancia de la parada a las caras (cm)",                      ncand, N);
  AddVarMaxSizeVF (output(), cand_faces_start,   "distancia del inicio a las caras (cm)",                        ncand, N);
  AddVarMaxSizeVF (output(), cand_axis_min,      "distancia mínima de un extremo al eje del haz (cm)",           ncand, N);
  AddVarMaxSizeVF (output(), cand_vtx_min,       "distancia mínima de un extremo al vértice (cm; -1 sin vértice)", ncand, N);
  AddVarMaxSizeVF (output(), cand_slice_min,     "distancia mínima de un extremo a la beam slice (cm; 0 dentro)", ncand, N);
  AddVarMaxSizeVF (output(), cand_cnn_trk,       "CNN traza media de la partícula",                              ncand, N);
  AddVarMaxSizeVF (output(), cand_cnn_em,        "CNN EM media de la partícula",                                 ncand, N);
  AddVarMaxSizeVF (output(), cand_cnn_michel,    "CNN Michel media de la partícula",                             ncand, N);
  AddVarMaxSizeVI (output(), cand_clearcosmic,   "IsClearCosmic de Pandora",                                     ncand, N);
  AddVarMaxSizeVI (output(), cand_cosmiccrit,    "CosmicCriteria del módulo",                                    ncand, N);
  AddVarMaxSizeVF (output(), cand_t0,            "T0 de Pandora (ns, -999 sin T0)",                              ncand, N);
  AddVarMaxSize3MF(output(), cand_start,         "posición del inicio (cm, con SCE)",                            ncand, N);
  AddVarMaxSize3MF(output(), cand_stop,          "posición de la parada (cm, con SCE)",                          ncand, N);
  AddVarMaxSizeVF (output(), cand_cosbeam,       "coseno inicio -> parada con el eje del haz",                   ncand, N);
  AddVarMaxSizeVF (output(), cand_diry_stop,     "componente y de la dirección hacia la parada",                 ncand, N);
  AddVarMaxSizeVF (output(), cand_trmean,        "media truncada del dE/dx (MeV/cm)",                            ncand, N);
  AddVarMaxSizeVF (output(), cand_trmean_body,   "media truncada sin 5 cm de cada extremo (MeV/cm)",             ncand, N);
  AddVarMaxSizeVF (output(), cand_intpeak,       "pico de dE/dx interior (media de 5 hits; MeV/cm)",             ncand, N);
  AddVarMaxSizeVF (output(), cand_intpeak_rr,    "residual range del pico interior (cm)",                        ncand, N);
  AddVarMaxSizeVI (output(), cand_ar_n5,         "hits (plano 2) a < 5 cm de la parada",                         ncand, N);
  AddVarMaxSizeVI (output(), cand_ar_n10,        "hits (plano 2) a < 10 cm de la parada",                        ncand, N);
  AddVarMaxSizeVI (output(), cand_ar_n20,        "hits (plano 2) a < 20 cm de la parada",                        ncand, N);
  AddVarMaxSizeVI (output(), cand_ar_nmichel5,   "hits con CNN Michel > 0,5 a < 5 cm de la parada",              ncand, N);
  AddVarMaxSizeVI (output(), cand_ar_nmichel10,  "hits con CNN Michel > 0,5 a < 10 cm de la parada",             ncand, N);
  AddVarMaxSizeVI (output(), cand_ar_nmichel20,  "hits con CNN Michel > 0,5 a < 20 cm de la parada",             ncand, N);
  AddVarMaxSizeVF (output(), cand_ar_michel5,    "CNN Michel media de los hits a < 5 cm de la parada",           ncand, N);
  AddVarMaxSizeVF (output(), cand_ar_michel10,   "CNN Michel media de los hits a < 10 cm de la parada",          ncand, N);
  AddVarMaxSizeVF (output(), cand_ar_michel20,   "CNN Michel media de los hits a < 20 cm de la parada",          ncand, N);
  AddVarMaxSizeVF (output(), cand_ar_charge5,    "carga a < 5 cm de la parada (ADC x tick)",                     ncand, N);
  AddVarMaxSizeVF (output(), cand_ar_charge10,   "carga a < 10 cm de la parada (ADC x tick)",                    ncand, N);
  AddVarMaxSizeVF (output(), cand_ar_charge20,   "carga a < 20 cm de la parada (ADC x tick)",                    ncand, N);
  AddVarMaxSizeVI (output(), cand_as_n5,         "hits a < 5 cm del inicio",                                     ncand, N);
  AddVarMaxSizeVI (output(), cand_as_n10,        "hits a < 10 cm del inicio",                                    ncand, N);
  AddVarMaxSizeVF (output(), cand_as_charge5,    "carga a < 5 cm del inicio",                                    ncand, N);
  AddVarMaxSizeVF (output(), cand_as_charge10,   "carga a < 10 cm del inicio",                                   ncand, N);
  AddVarMaxSizeVF (output(), cand_qcal_stop,     "dQdx·pitch/Integral, mediana de los hits propios a < 5 cm de la parada (-1 sin)", ncand, N);
  AddVarMaxSizeVF (output(), cand_qcal_start,    "dQdx·pitch/Integral, mediana de los hits propios a < 5 cm del inicio (-1 sin)",  ncand, N);
  AddVarMaxSizeVF (output(), cand_ecal_stop,     "dEdx·pitch/Integral (MeV por ADC x tick), parada (-1 sin)",   ncand, N);
  AddVarMaxSizeVF (output(), cand_ecal_start,    "dEdx·pitch/Integral (MeV por ADC x tick), inicio (-1 sin)",   ncand, N);
  AddVarMaxSizeVI (output(), cand_k_n,           "PFParticles con un extremo a < 10 cm del inicio",              ncand, N);
  AddVarMaxSizeVI (output(), cand_k_istrack,     "el de mayor dE/dx de esos es traza",                           ncand, N);
  AddVarMaxSizeVF (output(), cand_k_dedx,        "su dE/dx en ese extremo (MeV/cm)",                             ncand, N);
  AddVarMaxSizeVF (output(), cand_k_length,      "su longitud (cm)",                                             ncand, N);
  AddVarMaxSizeVI (output(), cand_ndau_trk,      "hijas traza (Pandora)",                                        ncand, N);
  AddVarMaxSizeVI (output(), cand_ndau_shw,      "hijas shower (Pandora)",                                       ncand, N);
  AddVarMaxSizeVI (output(), cand_dau_nearstop,  "hijas con un extremo a < 10 cm de la parada",                  ncand, N);
  AddVarMaxSizeVF (output(), cand_dau_maxmichel, "CNN Michel máxima de las hijas",                               ncand, N);
  AddVarMaxSizeVF (output(), cand_vc_dist,       "distancia vértice -> inicio (cm)",                             ncand, N);
  AddVarMaxSizeVF (output(), cand_vc_cover,      "fracción del segmento vértice -> inicio con puntos a < 2 cm",  ncand, N);
  AddVarMaxSizeVF (output(), cand_vc_maxgap,     "tramo vacío más largo de ese segmento (cm)",                   ncand, N);
  AddVarMaxSizeVF (output(), cand_lk_s_dv,       "enlace vértice -> inicio: distancia de su extremo al vértice (cm)", ncand, N);
  AddVarMaxSizeVF (output(), cand_lk_s_de,       "enlace vértice -> inicio: distancia de su otro extremo al inicio (cm)", ncand, N);
  AddVarMaxSizeVF (output(), cand_lk_s_len,      "enlace vértice -> inicio: longitud (cm)",                      ncand, N);
  AddVarMaxSizeVF (output(), cand_lk_s_dedx,     "enlace vértice -> inicio: dE/dx en el extremo del inicio",     ncand, N);
  AddVarMaxSizeVF (output(), cand_lk_p_dv,       "enlace vértice -> parada: distancia al vértice (cm)",          ncand, N);
  AddVarMaxSizeVF (output(), cand_lk_p_de,       "enlace vértice -> parada: distancia a la parada (cm)",         ncand, N);
  AddVarMaxSizeVF (output(), cand_dstart_v,      "distancia inicio - vértice (cm)",                              ncand, N);
  AddVarMaxSizeVF (output(), cand_dstop_v,       "distancia parada - vértice (cm)",                              ncand, N);
  AddVarMaxSizeVF (output(), cand_lkt_s_dv,      "MC, vértice perfecto: enlace con el inicio, extremo - vértice (cm)", ncand, N);
  AddVarMaxSizeVF (output(), cand_lkt_s_de,      "MC, vértice perfecto: enlace con el inicio, otro extremo - inicio (cm)", ncand, N);
  AddVarMaxSizeVF (output(), cand_lkt_p_dv,      "MC, vértice perfecto: enlace con la parada, extremo - vértice (cm)", ncand, N);
  AddVarMaxSizeVF (output(), cand_lkt_p_de,      "MC, vértice perfecto: enlace con la parada, otro extremo - parada (cm)", ncand, N);
  AddVarMaxSizeVF (output(), cand_dstart_tv,     "MC: distancia inicio - vértice perfecto (cm)",                 ncand, N);
  AddVarMaxSizeVF (output(), cand_dstop_tv,      "MC: distancia parada - vértice perfecto (cm)",                 ncand, N);
  AddVarMaxSizeVI (output(), cand_sh_nsp,        "shower: space points",                                         ncand, N);
  AddVarMaxSizeVF (output(), cand_sh_lin,        "shower: linealidad (valor propio mayor / suma)",               ncand, N);
  AddVarMaxSizeVF (output(), cand_sh_lencore,    "shower: longitud del núcleo (cm)",                             ncand, N);
  AddVarMaxSizeVF (output(), cand_sh_lenbragg,   "shower: longitud hasta el pico de Bragg (cm)",                 ncand, N);
  AddVarMaxSizeVF (output(), cand_sh_prange_core,"shower: p de rango con la longitud del núcleo (MeV/c)",        ncand, N);
  // truth
  AddVarMaxSizeVI (output(), cand_truepdg,          "truth: PDG",                                                   ncand, N);
  AddVarMaxSizeVI (output(), cand_trueparentpdg,    "truth: PDG de la madre (0 sin madre guardada)",                ncand, N);
  AddVarMaxSizeVI (output(), cand_trueproc,    "truth: proceso de creación",                                   ncand, N);
  AddVarMaxSizeVI (output(), cand_trueorigin,       "truth: Origin (2 cósmico, 4 haz)",                             ncand, N);
  AddVarMaxSizeVI (output(), cand_truefrombeam,     "truth: desciende del haz que dispara",                         ncand, N);
  AddVarMaxSizeVI (output(), cand_truesignal,       "truth: mu+ de K+ de la cadena del haz (señal antigua)",        ncand, N);
  AddVarMaxSizeVI (output(), cand_truesignalmuon,   "truth: signal muon (mu+ de K+ -> mu+ nu de una K+ en reposo)", ncand, N);
  AddVarMaxSizeVF (output(), cand_truekendmom,      "truth: momento final de su K madre (MeV/c; 0 en reposo; -1 si la madre no es K+)", ncand, N);
  AddVarMaxSizeVI (output(), cand_truekorigin,      "truth: origen de su K (0 1a interacción, 1 con K->K, 2 secundaria, 3 K del haz, 4 cadena cortada, 6 otra raíz, -1 no es mu+ de K+)", ncand, N);
  AddVarMaxSizeVF (output(), cand_truepur,          "truth: pureza",                                                ncand, N);
  AddVarMaxSizeVF (output(), cand_trueeff,          "truth: completitud",                                           ncand, N);
  AddVarMaxSizeVF (output(), cand_truelength,       "truth: distancia inicio-fin (cm)",                             ncand, N);
  AddVarMaxSize3MF(output(), cand_trueend,          "truth: posición final (cm, sin SCE)",                          ncand, N);
  AddVarMaxSizeVF (output(), cand_truemom,          "truth: momento inicial (MeV/c)",                               ncand, N);
  AddVarMaxSizeVF (output(), cand_truevtxerr,       "truth: distancia del vértice reco al final true del haz (cm)", ncand, N);
  AddVarMaxSizeVI (output(), cand_truelk_s_isk,     "truth: el enlace vértice -> inicio es la K madre",             ncand, N);
  // medida C (26-nov): truth del candidato a K al inicio del mu y longitud true de la K madre
  AddVarMaxSizeVI (output(), cand_k_truek,       "el candidato a K al inicio es la madre true del mu (1), no (0), sin candidato o truth (-1)", ncand, N);
  AddVarMaxSizeVF (output(), cand_k_truepur,     "pureza true del candidato a K al inicio",                                                  ncand, N);
  AddVarMaxSizeVF (output(), cand_k_trueeff,     "completitud true del candidato a K al inicio",                                             ncand, N);
  AddVarMaxSizeVF (output(), cand_truek_length,  "longitud true (inicio-fin) de la K+ madre del mu (cm; -1 si no hay)",                      ncand, N);
  // medida C (27-nov): forced mother (muCandUtils::ForcedMother): posibles K madre con un extremo a < 10 cm del inicio del mu
  AddVarMaxSizeVI (output(), cand_fm_n,          "forced mother: partículas con un extremo a < 10 cm del inicio del mu", ncand, N);
  AddVarMaxSizeVF (output(), cand_fm_parentdist, "forced mother: distancia del extremo más cercano de la madre de Pandora al inicio del mu (cm; -1 sin madre)", ncand, N);
  AddVarMaxSizeVF (output(), cand_fmc_angmax, "forced mother más cercana: mayor cambio de dirección a lo largo de la traza (grados, cuerdas de 3 cm)", ncand, N);
  AddVarMaxSizeVF (output(), cand_fmc_angmax_rr, "forced mother más cercana: distancia de ese punto a la parada (cm)", ncand, N);
  AddVarMaxSizeVF (output(), cand_fmc_prevdist, "forced mother más cercana: trozo anterior: distancia al otro extremo (cm; -1 si no hay a < 10 cm)", ncand, N);
  AddVarMaxSizeVF (output(), cand_fmc_prevangle, "forced mother más cercana: trozo anterior: ángulo entre los dos trozos (grados)", ncand, N);
  AddVarMaxSizeVF (output(), cand_fmc_prevlength, "forced mother más cercana: trozo anterior: longitud (cm)", ncand, N);
  AddVarMaxSizeVI (output(), cand_fmc_prevtruesame, "forced mother más cercana: truth: el trozo anterior es la misma partícula true (1), no (0), sin truth (-1)", ncand, N);
  AddVarMaxSizeVF (output(), cand_fmk_angmax, "forced mother de menor chi2 de K: mayor cambio de dirección a lo largo de la traza (grados, cuerdas de 3 cm)", ncand, N);
  AddVarMaxSizeVF (output(), cand_fmk_angmax_rr, "forced mother de menor chi2 de K: distancia de ese punto a la parada (cm)", ncand, N);
  AddVarMaxSizeVF (output(), cand_fmk_prevdist, "forced mother de menor chi2 de K: trozo anterior: distancia al otro extremo (cm; -1 si no hay a < 10 cm)", ncand, N);
  AddVarMaxSizeVF (output(), cand_fmk_prevangle, "forced mother de menor chi2 de K: trozo anterior: ángulo entre los dos trozos (grados)", ncand, N);
  AddVarMaxSizeVF (output(), cand_fmk_prevlength, "forced mother de menor chi2 de K: trozo anterior: longitud (cm)", ncand, N);
  AddVarMaxSizeVI (output(), cand_fmk_prevtruesame, "forced mother de menor chi2 de K: truth: el trozo anterior es la misma partícula true (1), no (0), sin truth (-1)", ncand, N);
  AddVarMaxSizeVF (output(), cand_fmc_farbeam, "forced mother más cercana: distancia del extremo lejano (inicio de la K) a la traza del primario de la beam slice (cm; -1 sin beam slice)", ncand, N);
  AddVarMaxSizeVF (output(), cand_fmc_farvtx, "forced mother más cercana: distancia del extremo lejano al vértice (final del primario; cm, -1 sin vértice)", ncand, N);
  AddVarMaxSizeVI (output(), cand_fmc_prevtruepdg, "forced mother más cercana: truth: PDG del trozo anterior (0 sin trozo o sin truth)", ncand, N);
  AddVarMaxSizeVI (output(), cand_fmc_prevtrueismother, "forced mother más cercana: truth: el trozo anterior es la K madre de la K (paso K+ -> K+: 1), no (0), sin truth (-1)", ncand, N);
  AddVarMaxSizeVF (output(), cand_fmc_prevchi2k, "forced mother más cercana: chi2 de K del trozo anterior con la parada en la unión (-1 sin trozo)", ncand, N);
  AddVarMaxSizeVF (output(), cand_fmc_prevdedx, "forced mother más cercana: dE/dx del trozo anterior en el extremo de la unión (MeV/cm; -1 sin trozo)", ncand, N);
  AddVarMaxSizeVI (output(), cand_fmc_farn5, "forced mother más cercana: partículas (ni la K ni el mu) con un extremo a < 5 cm del extremo lejano de la K", ncand, N);
  AddVarMaxSizeVI (output(), cand_fmc_farn10, "forced mother más cercana: partículas con un extremo a < 10 cm del extremo lejano de la K", ncand, N);
  AddVarMaxSizeVI (output(), cand_fmc_farhits10, "forced mother más cercana: hits de calorimetría (plano 2) de esas partículas a < 10 cm", ncand, N);
  // 1-dic (medida C): variables de la unión del extremo lejano que no dependen del haz (ForcedMotherExtras; -1 fuera de p 150-400)
  AddVarMaxSizeVI (output(), cand_fmc_jnhits5, "forced mother más cercana: hits del plano 2 a < 5 cm (hilo-tiempo) del extremo lejano, sin los de la K, el trozo anterior ni el mu (-1 sin hit)", ncand, N);
  AddVarMaxSizeVI (output(), cand_fmc_jnhits10, "forced mother más cercana: lo mismo a < 10 cm", ncand, N);
  AddVarMaxSizeVI (output(), cand_fmc_jnhits20, "forced mother más cercana: lo mismo a < 20 cm", ncand, N);
  AddVarMaxSizeVF (output(), cand_fmc_jncharge5, "forced mother más cercana: carga de esos hits a < 5 cm (ADC x tick)", ncand, N);
  AddVarMaxSizeVF (output(), cand_fmc_jncharge10, "forced mother más cercana: carga de esos hits a < 10 cm (ADC x tick)", ncand, N);
  AddVarMaxSizeVF (output(), cand_fmc_jncharge20, "forced mother más cercana: carga de esos hits a < 20 cm (ADC x tick)", ncand, N);
  AddVarMaxSizeVI (output(), cand_fmc_jnem10, "forced mother más cercana: de esos hits a < 10 cm, cuántos con CNN EM > 0,5", ncand, N);
  AddVarMaxSizeVF (output(), cand_fmc_fardedx, "forced mother más cercana: dE/dx de la K en el extremo lejano (MeV/cm)", ncand, N);
  AddVarMaxSizeVF (output(), cand_fmc_prevtrmean, "forced mother más cercana: trozo anterior: media truncada de dE/dx (MeV/cm; -1 sin trozo)", ncand, N);
  AddVarMaxSizeVF (output(), cand_fmc_prevcnnem, "forced mother más cercana: trozo anterior: puntuación CNN EM", ncand, N);
  AddVarMaxSizeVI (output(), cand_fmc_previstrack, "forced mother más cercana: trozo anterior: traza (1) o shower (0); -1 sin trozo", ncand, N);
  AddVarMaxSizeVF (output(), cand_fmc_prevfarfaces, "forced mother más cercana: trozo anterior: distancia de su otro extremo a las caras del volumen activo (cm, negativa fuera; -999 sin trozo)", ncand, N);
  AddVarMaxSizeVI (output(), cand_fmc_farnhip5, "forced mother más cercana: partículas con un extremo a < 5 cm del extremo lejano y media truncada > 3,5 MeV/cm", ncand, N);
  AddVarMaxSizeVI (output(), cand_fmc_farnshw10, "forced mother más cercana: showers con un extremo a < 10 cm del extremo lejano", ncand, N);
  AddVarMaxSizeVF (output(), cand_fmc_faronbody, "forced mother más cercana: distancia del extremo lejano al cuerpo de otra traza (a más de 5 cm de sus extremos; -1 si no hay a < 10 cm)", ncand, N);
  // 2-dic (medida C): multiplicidad con objetos completos y traza entrante en la unión
  AddVarMaxSizeVI (output(), cand_fmc_farn5c,     "forced mother más cercana: objetos completos (con hits o trayectoria) con un extremo a < 5 cm del extremo lejano", ncand, N);
  AddVarMaxSizeVI (output(), cand_fmc_farn10c,    "forced mother más cercana: objetos completos con un extremo a < 10 cm del extremo lejano", ncand, N);
  AddVarMaxSizeVI (output(), cand_fmc_farnshw10c, "forced mother más cercana: showers completos (Type kShower) con un extremo a < 10 cm del extremo lejano", ncand, N);
  AddVarMaxSizeVI (output(), cand_fmc_farntrk5c,  "forced mother más cercana: trazas completas (o con traza forzada) con un extremo a < 5 cm del extremo lejano", ncand, N);
  AddVarMaxSizeVF (output(), cand_fmc_inlength,   "forced mother más cercana: longitud de la traza entrante (la traza completa más larga con un extremo a < 5 cm del extremo lejano; -1 si no hay)", ncand, N);
  AddVarMaxSizeVF (output(), cand_fmc_intrmean,   "forced mother más cercana: media truncada de dE/dx de la traza entrante (MeV/cm)", ncand, N);
  AddVarMaxSizeVF (output(), cand_fmc_inangle,    "forced mother más cercana: ángulo entre la traza entrante (sentido de llegada) y la K (grados)", ncand, N);
  AddVarMaxSizeVF (output(), cand_fmc_infaces,    "forced mother más cercana: distancia del otro extremo de la traza entrante a las caras del volumen activo (negativa fuera)", ncand, N);
  AddVarMaxSizeVI (output(), cand_hseg_n, "ángulos locales con los hits del plano 2 (segmentos de 3 cm): pares de segmentos (-1 sin calcular: fuera de p 150-400)", ncand, N);
  AddVarMaxSizeVI (output(), cand_hseg_n5, "ángulos locales del candidato: pares con |ángulo| > 5 grados", ncand, N);
  AddVarMaxSizeVI (output(), cand_hseg_n10, "ángulos locales del candidato: pares con |ángulo| > 10 grados", ncand, N);
  AddVarMaxSizeVF (output(), cand_hseg_max, "ángulos locales del candidato: mayor |ángulo| (grados)", ncand, N);
  AddVarMaxSizeVF (output(), cand_hseg_maxrr, "ángulos locales del candidato: rango residual de ese par (cm)", ncand, N);
  AddVarMaxSizeVF (output(), cand_hseg_med, "ángulos locales del candidato: mediana de |ángulo| (grados)", ncand, N);
  AddVarMaxSizeVI (output(), cand_fmc_hseg_n, "forced mother más cercana: ángulos locales con los hits (segmentos de 3 cm): pares", ncand, N);
  AddVarMaxSizeVI (output(), cand_fmc_hseg_n5, "forced mother más cercana: pares con |ángulo| > 5 grados", ncand, N);
  AddVarMaxSizeVI (output(), cand_fmc_hseg_n10, "forced mother más cercana: pares con |ángulo| > 10 grados", ncand, N);
  AddVarMaxSizeVF (output(), cand_fmc_hseg_max, "forced mother más cercana: mayor |ángulo| local (grados)", ncand, N);
  AddVarMaxSizeVF (output(), cand_fmc_hseg_maxrr, "forced mother más cercana: rango residual de ese par (cm)", ncand, N);
  AddVarMaxSizeVF (output(), cand_fmc_hseg_med, "forced mother más cercana: mediana de |ángulo| local (grados)", ncand, N);
  AddVarMaxSizeVF (output(), cand_fmc_farz, "forced mother más cercana: z del extremo lejano (cm, con SCE)", ncand, N);
  AddVarMaxSizeVF (output(), cand_fmk_farbeam, "forced mother de menor chi2 de K: distancia del extremo lejano (inicio de la K) a la traza del primario de la beam slice (cm; -1 sin beam slice)", ncand, N);
  AddVarMaxSizeVF (output(), cand_fmk_farvtx, "forced mother de menor chi2 de K: distancia del extremo lejano al vértice (final del primario; cm, -1 sin vértice)", ncand, N);
  AddVarMaxSizeVF (output(), cand_fmk_farz, "forced mother de menor chi2 de K: z del extremo lejano (cm, con SCE)", ncand, N);
  AddVarMaxSizeVF (output(), cand_truek_angmax, "truth, K madre del mu: mayor ángulo entre pasos consecutivos de la trayectoria true (grados; -1 sin trayectoria)", ncand, N);
  AddVarMaxSizeVF (output(), cand_truek_keatmax, "truth, K madre del mu: energía cinética de la K antes de ese paso (MeV)", ncand, N);
  AddVarMaxSizeVF (output(), cand_truek_ke0, "truth, K madre del mu: energía cinética inicial de la K (MeV)", ncand, N);
  AddVarMaxSizeVI (output(), cand_truek_n10, "truth, K madre del mu: pasos con ángulo > 10 grados", ncand, N);
  AddVarMaxSizeVI (output(), cand_truek_n20, "truth, K madre del mu: pasos con ángulo > 20 grados", ncand, N);
  AddVarMaxSizeVI (output(), cand_truek_n30, "truth, K madre del mu: pasos con ángulo > 30 grados", ncand, N);
  AddVarMaxSizeVI (output(), cand_truek_ntrj, "truth, K madre del mu: puntos de la trayectoria true", ncand, N);
  AddVarMaxSizeVI (output(), cand_truekc_npieces, "truth, cadena de la K madre (TrueKChain): trozos de la cadena K+ -> K+", ncand, N);
  AddVarMaxSizeVI (output(), cand_truekc_nel20, "truth, cadena de la K madre (TrueKChain): dispersiones elásticas > 20 grados (todos los trozos)", ncand, N);
  AddVarMaxSizeVI (output(), cand_truekc_nel30, "truth, cadena de la K madre (TrueKChain): dispersiones elásticas > 30 grados", ncand, N);
  AddVarMaxSizeVI (output(), cand_truekc_nqe20, "truth, cadena de la K madre (TrueKChain): pasos quasi-elásticos K+ -> K+ > 20 grados", ncand, N);
  AddVarMaxSizeVI (output(), cand_truekc_nqe30, "truth, cadena de la K madre (TrueKChain): pasos quasi-elásticos > 30 grados", ncand, N);
  AddVarMaxSizeVI (output(), cand_truekc_nel20low, "truth, cadena de la K madre (TrueKChain): elásticas > 20 grados con la K por debajo de 400 MeV", ncand, N);
  AddVarMaxSizeVI (output(), cand_truekc_nqe20low, "truth, cadena de la K madre (TrueKChain): quasi-elásticos > 20 grados con la K por debajo de 400 MeV", ncand, N);
  AddVarMaxSizeVI (output(), cand_truekc_maxisqe, "truth, cadena de la K madre (TrueKChain): la mayor dispersión es quasi-elástica (1) o elástica (0)", ncand, N);
  AddVarMaxSizeVF (output(), cand_truekc_length, "truth, cadena de la K madre (TrueKChain): longitud total de la cadena (suma de inicio-final de cada trozo, cm)", ncand, N);
  AddVarMaxSizeVF (output(), cand_truekc_angmax, "truth, cadena de la K madre (TrueKChain): mayor dispersión de la cadena (grados)", ncand, N);
  AddVarMaxSizeVF (output(), cand_truekc_keatmax, "truth, cadena de la K madre (TrueKChain): energía cinética de la K antes de ella (MeV)", ncand, N);
  AddVarMaxSizeVF (output(), cand_truekc_ke0, "truth, cadena de la K madre (TrueKChain): energía cinética inicial del primer trozo (MeV)", ncand, N);
  AddVarMaxSizeVI (output(), cand_truekc_nhe, "truth, cadena de la K madre: elásticas hadrónicas (proceso hadElastic de Geant4), todas", ncand, N);
  AddVarMaxSizeVI (output(), cand_truekc_nhe5, "truth, cadena de la K madre: elásticas hadrónicas (hadElastic) > 5 grados", ncand, N);
  AddVarMaxSizeVI (output(), cand_truekc_nhe10, "truth, cadena de la K madre: elásticas hadrónicas (hadElastic) > 10 grados", ncand, N);
  AddVarMaxSizeVI (output(), cand_truekc_nqe5, "truth, cadena de la K madre: pasos quasi-elásticos K+ -> K+ > 5 grados", ncand, N);
  AddVarMaxSizeVI (output(), cand_truekc_nqe10, "truth, cadena de la K madre: pasos quasi-elásticos K+ -> K+ > 10 grados", ncand, N);
  AddVarMaxSizeVI (output(), cand_truekc_ncs5, "truth, cadena de la K madre: dispersiones de Coulomb simples (CoulombScat) > 5 grados", ncand, N);
  AddVarMaxSizeVF (output(), cand_truekc_heangmax, "truth, cadena de la K madre: mayor elástica hadrónica (grados; -1 sin ninguna)", ncand, N);
  AddVarMaxSizeVF (output(), cand_truekc_hekeatmax, "truth, cadena de la K madre: energía cinética de la K antes de esa elástica (MeV)", ncand, N);
  AddVarMaxSizeVI (output(), cand_truekc_trnel, "truth, cadena de la K madre, transporte: elásticas (hadElastic) en el volumen activo", ncand, N);
  AddVarMaxSizeVI (output(), cand_truekc_trninel, "truth, cadena de la K madre, transporte: inelásticas (pasos K+ -> K+) en el volumen activo", ncand, N);
  AddVarMaxSizeVF (output(), cand_truekc_triel, "truth, cadena de la K madre, transporte: n_Ar int sigma_el dx en el volumen activo (peso s^trnel exp(-(s-1) triel))", ncand, N);
  AddVarMaxSizeVF (output(), cand_truekc_triinel, "truth, cadena de la K madre, transporte: n_Ar int sigma_inel dx en el volumen activo", ncand, N);
  AddVarMaxSizeVI (output(), cand_truekc_trok, "truth, cadena de la K madre, transporte: 1 todos los trozos con trayectoria, 0 alguno sin ella, -1 sin tabla", ncand, N);
  AddVarMaxSizeVI (output(), cand_fmc_truekchain, "forced mother más cercana: es una K+ anterior de la cadena (pasos K+ -> K+) de la K madre del candidato (1), no (0), -1 sin ella o sin K madre", ncand, N);
  AddVarMaxSizeVF (output(), cand_fmc_dist, "forced mother más cercana: distancia de su extremo cercano al inicio del mu (cm)", ncand, N);
  AddVarMaxSizeVF (output(), cand_fmc_length, "forced mother más cercana: longitud (cm)", ncand, N);
  AddVarMaxSizeVF (output(), cand_fmc_chi2k, "forced mother más cercana: chi2/ndf de K con la parada en el extremo cercano", ncand, N);
  AddVarMaxSizeVF (output(), cand_fmc_chi2p, "forced mother más cercana: chi2/ndf de p, misma parada", ncand, N);
  AddVarMaxSizeVF (output(), cand_fmc_chi2mu, "forced mother más cercana: chi2/ndf de mu, misma parada", ncand, N);
  AddVarMaxSizeVF (output(), cand_fmc_dedx, "forced mother más cercana: dE/dx medio a < 5 cm del extremo cercano (MeV/cm)", ncand, N);
  AddVarMaxSizeVI (output(), cand_fmc_istrack, "forced mother más cercana: es traza (1) o traza forzada (0)", ncand, N);
  AddVarMaxSizeVI (output(), cand_fmc_isparent, "forced mother más cercana: es la madre de Pandora del mu", ncand, N);
  AddVarMaxSizeVI (output(), cand_fmc_nhits, "forced mother más cercana: hits de calorimetría", ncand, N);
  AddVarMaxSizeVI (output(), cand_fmc_truek, "forced mother más cercana: truth: es la madre true del mu (1), no (0), sin truth (-1)", ncand, N);
  AddVarMaxSizeVI (output(), cand_fmc_truepdg, "forced mother más cercana: truth: PDG", ncand, N);
  AddVarMaxSizeVF (output(), cand_fmk_dist, "forced mother de menor chi2 de K: distancia de su extremo cercano al inicio del mu (cm)", ncand, N);
  AddVarMaxSizeVF (output(), cand_fmk_length, "forced mother de menor chi2 de K: longitud (cm)", ncand, N);
  AddVarMaxSizeVF (output(), cand_fmk_chi2k, "forced mother de menor chi2 de K: chi2/ndf de K con la parada en el extremo cercano", ncand, N);
  AddVarMaxSizeVF (output(), cand_fmk_chi2p, "forced mother de menor chi2 de K: chi2/ndf de p, misma parada", ncand, N);
  AddVarMaxSizeVF (output(), cand_fmk_chi2mu, "forced mother de menor chi2 de K: chi2/ndf de mu, misma parada", ncand, N);
  AddVarMaxSizeVF (output(), cand_fmk_dedx, "forced mother de menor chi2 de K: dE/dx medio a < 5 cm del extremo cercano (MeV/cm)", ncand, N);
  AddVarMaxSizeVI (output(), cand_fmk_istrack, "forced mother de menor chi2 de K: es traza (1) o traza forzada (0)", ncand, N);
  AddVarMaxSizeVI (output(), cand_fmk_isparent, "forced mother de menor chi2 de K: es la madre de Pandora del mu", ncand, N);
  AddVarMaxSizeVI (output(), cand_fmk_nhits, "forced mother de menor chi2 de K: hits de calorimetría", ncand, N);
  AddVarMaxSizeVI (output(), cand_fmk_truek, "forced mother de menor chi2 de K: truth: es la madre true del mu (1), no (0), sin truth (-1)", ncand, N);
  AddVarMaxSizeVI (output(), cand_fmk_truepdg, "forced mother de menor chi2 de K: truth: PDG", ncand, N);
}

//********************************************************************
void secondaryKaonProductionXSAnalysis::DefineTruthTree(){
//********************************************************************

  // Variables from baseAnalysis (run, event, ...)   (highland/src/highland2/baseAnalysis)
  baseAnalysis::DefineTruthTree();

  if(_FillBeamInstrumentationInfo)
    standardPDTree::AddStandardVariables_BeamInstrumentationTrue(output());

  AddVarI  (output(), truemu_korigin,   "origen de la K (0 1a interacción, 1 con K->K, 2 secundaria, 3 K del haz, 4 cadena cortada, 6 otra raíz, -1 no es mu+ de K+)");
  AddVarFixVF(output(), truemu_kmodel_w, Form("peso de producción de la K+ madre del mu por modelo (nominal %s; modelos %s; 1 sin tablas)",
                                              KaonProductionModels::Instance().Nominal().c_str(), KaonProductionModels::Instance().ModelList().c_str()), KaonProductionModels::kMaxModels);
  AddVarFixVI(output(), truemu_level_full, "como accum_level[rama], con toda la información guardada (vista completa de los eventos con volcado)", 2);
  AddVarF  (output(), truemu_mom,       "momento del mu (MeV/c)");
  AddVarF  (output(), truemu_kmomend,   "momento final de la K madre (MeV/c; -1 sin madre K guardada)");
  AddVar3VF(output(), truemu_start,     "inicio del mu (cm)");
  AddVar3VF(output(), truemu_end,       "final del mu (cm)");
  AddVarI  (output(), truemu_contained, "inicio y final en el volumen activo");
  // medida C (26-nov): la K madre y su reconstrucción (todos los PFParticles guardados del evento)
  AddVarF  (output(), truek_length,      "longitud true (inicio-fin) de la K+ madre (cm; -1 sin madre K+)");
  AddVarI  (output(), truek_nreco,       "PFParticles cuya partícula true es la K madre");
  AddVarF  (output(), truek_besteff,     "completitud del de mayor completitud de esos (-1 si no hay)");
  AddVarF  (output(), truek_bestpur,     "su pureza");
  AddVarF  (output(), truek_bestlength,  "su longitud reconstruida (cm; traza o traza forzada)");
  AddVarI  (output(), truek_bestistrack, "es traza (1) o shower (0)");
  // medida C (27-nov): dispersiones true de la K madre (muCandUtils::TrueScatter)
  AddVarF  (output(), truek_angmax,      "mayor ángulo entre pasos consecutivos de la trayectoria true de la K (grados; -1 sin trayectoria)");
  AddVarF  (output(), truek_keatmax,     "energía cinética de la K antes de ese paso (MeV)");
  AddVarF  (output(), truek_ke0,         "energía cinética inicial de la K (MeV)");
  AddVarI  (output(), truek_n10,         "pasos con ángulo > 10 grados");
  AddVarI  (output(), truek_n20,         "pasos con ángulo > 20 grados");
  AddVarI  (output(), truek_n30,         "pasos con ángulo > 30 grados");
  AddVarI  (output(), truek_ntrj,        "puntos de la trayectoria true de la K");
  // medida C (27-nov): cadena K+ -> K+ completa (muCandUtils::TrueKChain): elásticas y quasi-elásticas
  AddVarI  (output(), truekc_npieces, "cadena de la K madre: trozos de la cadena K+ -> K+");
  AddVarI  (output(), truekc_nel20, "cadena de la K madre: dispersiones elásticas > 20 grados (todos los trozos)");
  AddVarI  (output(), truekc_nel30, "cadena de la K madre: dispersiones elásticas > 30 grados");
  AddVarI  (output(), truekc_nqe20, "cadena de la K madre: pasos quasi-elásticos K+ -> K+ > 20 grados");
  AddVarI  (output(), truekc_nqe30, "cadena de la K madre: pasos quasi-elásticos > 30 grados");
  AddVarI  (output(), truekc_nel20low, "cadena de la K madre: elásticas > 20 grados con la K por debajo de 400 MeV");
  AddVarI  (output(), truekc_nqe20low, "cadena de la K madre: quasi-elásticos > 20 grados con la K por debajo de 400 MeV");
  AddVarI  (output(), truekc_maxisqe, "cadena de la K madre: la mayor dispersión es quasi-elástica (1) o elástica (0)");
  AddVarF  (output(), truekc_length, "cadena de la K madre: longitud total de la cadena (suma de inicio-final de cada trozo, cm)");
  AddVarF  (output(), truekc_angmax, "cadena de la K madre: mayor dispersión de la cadena (grados)");
  AddVarF  (output(), truekc_keatmax, "cadena de la K madre: energía cinética de la K antes de ella (MeV)");
  AddVarF  (output(), truekc_ke0, "cadena de la K madre: energía cinética inicial del primer trozo (MeV)");
  AddVarI  (output(), truekc_nhe, "cadena de la K madre: elásticas hadrónicas (proceso hadElastic de Geant4), todas");
  AddVarI  (output(), truekc_nhe5, "cadena de la K madre: elásticas hadrónicas (hadElastic) > 5 grados");
  AddVarI  (output(), truekc_nhe10, "cadena de la K madre: elásticas hadrónicas (hadElastic) > 10 grados");
  AddVarI  (output(), truekc_nqe5, "cadena de la K madre: pasos quasi-elásticos K+ -> K+ > 5 grados");
  AddVarI  (output(), truekc_nqe10, "cadena de la K madre: pasos quasi-elásticos K+ -> K+ > 10 grados");
  AddVarI  (output(), truekc_ncs5, "cadena de la K madre: dispersiones de Coulomb simples (CoulombScat) > 5 grados");
  AddVarF  (output(), truekc_heangmax, "cadena de la K madre: mayor elástica hadrónica (grados; -1 sin ninguna)");
  AddVarF  (output(), truekc_hekeatmax, "cadena de la K madre: energía cinética de la K antes de esa elástica (MeV)");
  AddVarI  (output(), truekc_trnel, "cadena de la K madre, transporte: elásticas (hadElastic) en el volumen activo");
  AddVarI  (output(), truekc_trninel, "cadena de la K madre, transporte: inelásticas (pasos K+ -> K+) en el volumen activo");
  AddVarF  (output(), truekc_triel, "cadena de la K madre, transporte: n_Ar int sigma_el dx en el volumen activo; peso de una escala s de la sección eficaz elástica: s^trnel exp(-(s-1) triel)");
  AddVarF  (output(), truekc_triinel, "cadena de la K madre, transporte: n_Ar int sigma_inel dx en el volumen activo; peso: s^trninel exp(-(s-1) triinel)");
  AddVarI  (output(), truekc_trok, "cadena de la K madre, transporte: 1 todos los trozos con trayectoria, 0 alguno sin ella, -1 sin tabla de secciones eficaces");
  AddVarFixVF(output(), truekc_lent, "cadena de la K madre: longitud en el volumen activo (cm) por intervalo de energía cinética de la K, 0-50, 50-100, 100-200, 200-300, 300-400, 400-600, 600-1000, > 1000 MeV (thin slice de C)", muCandUtils::TrueKChainInfo::kNT);
  AddVarFixVF(output(), truekc_heang, "cadena de la K madre: ángulo de cada elástica hadrónica (hadElastic), desde la parada hacia atrás (grados; -1 sin ella)", muCandUtils::TrueKChainInfo::kNScat);
  AddVarFixVF(output(), truekc_heke, "cadena de la K madre: energía cinética de la K antes de cada elástica (MeV)", muCandUtils::TrueKChainInfo::kNScat);
  AddVarFixVF(output(), truekc_qeang, "cadena de la K madre: ángulo de cada paso quasi-elástico K+ -> K+, desde la parada hacia atrás (grados; -1 sin él)", muCandUtils::TrueKChainInfo::kNScat);
  AddVarFixVF(output(), truekc_qeke, "cadena de la K madre: energía cinética de la K madre al final, en cada paso quasi-elástico (MeV)", muCandUtils::TrueKChainInfo::kNScat);
  // variables del haz del evento (27-nov), copiadas del árbol ana para las eficiencias sin cruzar árboles
  AddVarI  (output(), hasslice,          "hay beam slice (como en ana)");
  AddVarI  (output(), beam_quality_sce,  "calidad del haz con SCE (como en ana)");
  AddVar3VF(output(), beam_reach,        "alcance del haz (como en ana)");
}

//********************************************************************
void secondaryKaonProductionXSAnalysis::FillMicroTrees(bool addBase){
//********************************************************************

  // Variables from baseAnalysis (run, event, ...)  (highland/src/highland2/baseAnalysis)
  if (addBase) baseAnalysis::FillMicroTreesBase(addBase);

  // Fill standard variables for the PD analysis (those methods are in highlandPD/src/pdUtils/standardPDTree.cxx)
  standardPDTree::FillStandardVariables_EventInfo(output(), &GetEvent());
  if(_FillBeamInstrumentationInfo){
    standardPDTree::FillStandardVariables_BeamInstrumentationReco(output(), GetSpill().Beam);
    standardPDTree::FillStandardVariables_BeamInstrumentationTrue(output(), GetSpill().Beam);
  }
  // sin beam slice no hay primario (MainTrack nulo): las funciones de standardPDTree no rellenan nada
  if(_FillBeamParticleInfo && box().MainTrack){
    standardPDTree::FillStandardVariables_BeamParticleReco(output(), box().MainTrack);
    standardPDTree::FillStandardVariables_BeamParticleTrue(output(), box().MainTrack);
    if(_FillBeamParticleHitsInfo)
      standardPDTree::FillStandardVariables_BeamParticleHitsReco(output(), box().MainTrack);
    if(_FillBeamParticleDaughtersInfo){
      int ndau = std::min(20,(int)box().MainTrack->Daughters.size());
      for(int i = 0; i < ndau; i++){
        standardPDTree::FillStandardVariables_BeamParticleDaughtersReco(output(), static_cast<AnaParticlePD*>(box().MainTrack->Daughters[i]));
        standardPDTree::FillStandardVariables_BeamParticleDaughtersTrue(output(), static_cast<AnaParticlePD*>(box().MainTrack->Daughters[i]));
        output().IncrementCounter(standardPDTree::seltrk_ndau);
      }
    }
  }

  // -------- evento --------
  const AnaEventInfoPD* info = static_cast<AnaEventInfoPD*>(GetEvent().EventInfo);
  output().FillVar(fulldump, (Int_t)(info && info->FullDump));
  for(int ib = 0; ib < 2; ib++){
    output().FillVectorVar(sel_fitlevel,   muCandCuts::kFitLevel[ib], ib);
    output().FillVectorVar(sel_countlevel, muCandCuts::kCountLevel[ib], ib);
  }
  const ToyBoxMuCand& b = box();
  bool slice = false;
  for(const muCandUtils::Candidate& c : b.Candidates)if(c.hasSlice){ slice = true; break; }
  output().FillVar(hasslice, (Int_t)slice);
  _beamEv.hasslice = slice;
  { float w[KaonProductionModels::kMaxModels]; for(float& x : w)x = 1;
    KaonProductionModels::Instance().EventWeights(GetSpill().TrueParticles, w);
    output().FillVectorVarFromArray(kmodel_w, w, KaonProductionModels::kMaxModels); }
  output().FillVar(hasvertex, (Int_t)b.HasVertex);
  { Int_t q = -1; Float_t st[3] = {-999, -999, -999}; Float_t cosbi = -999; Float_t dsce[3] = {-999, -999, -999}, dbi[3] = {-999, -999, -999};
    AnaEventPD* ev = static_cast<AnaEventPD*>(&GetEvent());
    AnaParticlePD* prim = pdAnaUtils::GetBeamParticleInTPC(ev);
    const AnaBeamPD* beam = static_cast<const AnaBeamPD*>(ev->Beam);
    const AnaParticlePD* bi = (beam && beam->BeamParticle) ? static_cast<const AnaParticlePD*>(beam->BeamParticle) : nullptr;
    if(prim && bi){
      // con la corrección del SCE encendida (4-dic) el primario ya viene corregido; si no, una copia corregida
      AnaParticlePD* cp = _ApplySCECorrection ? nullptr : prim->Clone();
      if(cp){
        const SpaceCharge& sce = pd::services().SCE();
        if(cp->TrjPoints.empty())sce.ApplyParticlePositionCorrection(cp);
        else{ sce.ApplyTrjPointPositionCorrection(cp); sce.ApplyTrjPointDirectionCorrection(cp); pdAnaUtils::ComputeParticlePositionAndDirection(cp); }
      }
      const AnaParticlePD* sp = cp ? cp : prim;
      double mx, my, mz, sx, sy, sz, mincos;
      pdAnaUtils::GetBeamQualityCuts(ev, mx, my, mz, sx, sy, sz, mincos);
      double c = 0; for(int i = 0; i < 3; i++)c += sp->DirectionStart[i]*bi->DirectionEnd[i];
      for(int i = 0; i < 3; i++){ st[i] = sp->PositionStart[i]; dsce[i] = sp->DirectionStart[i]; dbi[i] = bi->DirectionEnd[i]; }
      cosbi = c;
      q = std::abs(st[0] - mx)/sx < 3 && std::abs(st[1] - my)/sy < 3 && std::abs(st[2] - mz)/sz < 3 && c > mincos;
      delete cp;
    }
    output().FillVar(beam_quality_sce, q); output().FillVectorVarFromArray(beam_start_sce, st, 3); output().FillVar(beam_cos_bi, cosbi);
    output().FillVectorVarFromArray(beam_dir_sce, dsce, 3); output().FillVectorVarFromArray(beam_dir_bi, dbi, 3);
    if(beam){
      output().FillVar(beam_trigger, beam->BeamTrigger); output().FillVar(beam_tof, (Float_t)beam->TOF);
      Int_t cs[2]; Float_t ct[2], cpr[2]; for(int i = 0; i < 2; i++){ cs[i] = beam->CerenkovStatus[i]; ct[i] = beam->CerenkovTime[i]; cpr[i] = beam->CerenkovPressure[i]; }
      output().FillVectorVarFromArray(beam_ckov_status, cs, 2); output().FillVectorVarFromArray(beam_ckov_time, ct, 2);
      output().FillVectorVarFromArray(beam_ckov_pressure, cpr, 2);
      output().FillVar(beam_tracktime, beam->BeamTrackTime);
      Int_t nf[3]; for(int i = 0; i < 3; i++)nf[i] = beam->nFibers[i];
      output().FillVectorVarFromArray(beam_nfibers, nf, 3); output().FillVar(beam_nmomenta, (Int_t)beam->nMomenta);
    }
    _beamEv.quality = q; }
  { AnaEventPD* ev = static_cast<AnaEventPD*>(&GetEvent());
    std::vector<AnaParticlePD*> parts;
    for(int i = 0; i < ev->nParticles; i++)parts.push_back(static_cast<AnaParticlePD*>(ev->Particles[i]));
    const AnaEventInfoPD* inf = static_cast<AnaEventInfoPD*>(ev->EventInfo);
    TVector3 r(-999, -999, -999);
    const int n = muCandUtils::BeamReach(pdAnaUtils::GetBeamParticleInTPC(ev), parts, inf && inf->FullDump, r);
    Float_t rr[3] = {(Float_t)r.X(), (Float_t)r.Y(), (Float_t)r.Z()}; if(n < 0)rr[0] = rr[1] = rr[2] = -999;
    output().FillVectorVarFromArray(beam_reach, rr, 3); output().FillVar(beam_reach_n, n);
    for(int i = 0; i < 3; i++)_beamEv.reach[i] = rr[i];
    const muCandUtils::BeamInt bi = muCandUtils::BeamInteraction(pdAnaUtils::GetBeamParticleInTPC(ev));
    output().FillVar(beam_kinkmax, bi.kinkMax); output().FillVar(beam_kinkmax_s, bi.kinkMaxS); output().FillVar(beam_kinkmax_z, bi.kinkMaxZ);
    output().FillVar(beam_peakmax, bi.peakMax); output().FillVar(beam_peakmax_s, bi.peakMaxS);
    output().FillVar(beam_int_s, bi.intS); output().FillVar(beam_int_z, bi.intZ); output().FillVar(beam_int_kink, bi.intKink); output().FillVar(beam_int_dedx, bi.intdEdx);
    output().FillVar(beam_nhits, bi.nHits); }
  output().FillVectorVarFromArray(vertex, b.VertexPos, 3);
  output().FillVar(nmucand_presel, b.NPreselected);
  { Int_t n = 0; for(size_t i = 0; i < b.Candidates.size(); i++)if(b.View[i] == 0)n++; output().FillVar(nmucand, n); }
  {
    const AnaBeamPD* beam = static_cast<AnaBeamPD*>(GetSpill().Beam);
    output().FillVar(beam_species, beam ? BeamSpecies(beam->PDGs) : -1);
    const AnaTrueParticleB* bt = (beam && beam->BeamParticle) ? static_cast<AnaTrueParticleB*>(beam->BeamParticle->TrueObject) : nullptr;
    output().FillVar(beam_truespecies, bt ? BeamSpecies(bt->PDG) : -1);
  }
  output().FillVar(hastruevertex, (Int_t)b.HasTrueVertex);
  output().FillVectorVarFromArray(truevertex, b.TrueVertexPos, 3);

  // -------- candidatos --------
  // Uno por posición de los vectores cand_*, en el orden de SavedCandidates (el mismo que en FillCategories). Las
  // variables referidas a la parada (chi2, dE/dx, caras) usan el extremo de mayor dE/dx (ver muCandCuts).
  for(int i : SavedCandidates()){
    const muCandUtils::Candidate& c = b.Candidates[i];
    output().FillVectorVar(cand_pop,           b.Population[i]);
    output().FillVectorVar(cand_level,         b.Level[i]);
    output().FillVectorVar(cand_savemode,      b.SaveMode[i]);
    output().FillVectorVar(cand_isshower,      c.isShower);
    output().FillVectorVar(cand_complete,      c.complete);
    output().FillVectorVar(cand_isprimary,     c.isPrimary);
    output().FillVectorVar(cand_ndau,          c.nDaughters);
    output().FillVectorVar(cand_length,        c.length);
    output().FillVectorVar(cand_prange,        c.pRange);
    output().FillVectorVar(cand_chi2mu,        (Float_t)muCandCuts::Chi2MuStop(c));
    output().FillVectorVar(cand_chi2mu_other,  (Float_t)muCandCuts::Chi2MuOther(c));
    { const double s = muCandCuts::Chi2MuStop(c), o = muCandCuts::Chi2MuOther(c);
      output().FillVectorVar(cand_chi2mu_min, (Float_t)((o >= 0 && (s < 0 || o < s)) ? o : s)); }
    output().FillVectorVar(cand_chi2mu_trim,   c.chi2muTrim);
    output().FillVectorVar(cand_chi2mu_trimcm, c.chi2muTrimCm);
    output().FillVectorVar(cand_chi2mu_trimboth, c.chi2muTrimBoth);
    output().FillVectorVar(cand_michel_own,    c.michelOwnStop);
    output().FillVectorVar(cand_nmichel_own,   c.nMichelOwnStop);
    output().FillVectorVar(cand_chi2p,         (Float_t)muCandCuts::Chi2pStop(c));
    output().FillVectorVar(cand_dedx_stop,     (Float_t)muCandCuts::dEdxStop(c));
    output().FillVectorVar(cand_dedx_start,    (Float_t)muCandCuts::dEdxStart(c));
    output().FillVectorVar(cand_faces_stop,    (Float_t)muCandCuts::FacesStop(c));
    output().FillVectorVar(cand_faces_start,   (Float_t)muCandCuts::FacesStart(c));
    output().FillVectorVar(cand_axis_min,      (Float_t)muCandCuts::AxisMin(c));
    output().FillVectorVar(cand_vtx_min,       (Float_t)muCandCuts::VertexMin(c));
    output().FillVectorVar(cand_slice_min,     (Float_t)std::min(c.sliceA, c.sliceB));
    output().FillVectorVar(cand_cnn_trk,       c.cnnTrk);
    output().FillVectorVar(cand_cnn_em,        c.cnnEM);
    output().FillVectorVar(cand_cnn_michel,    c.cnnMichel);
    output().FillVectorVar(cand_clearcosmic,   c.clearCosmic);
    output().FillVectorVar(cand_cosmiccrit,    c.cosmicCriteria);
    output().FillVectorVar(cand_t0,            c.t0);
    const Float_t start[3] = {c.startX, c.startY, c.startZ}, stop[3] = {c.stopX, c.stopY, c.stopZ};
    output().FillMatrixVarFromArray(cand_start, start, 3);
    output().FillMatrixVarFromArray(cand_stop,  stop,  3);
    output().FillVectorVar(cand_cosbeam,       c.cosBeam);
    output().FillVectorVar(cand_diry_stop,     c.dirYStop);
    output().FillVectorVar(cand_trmean,        c.trMean);
    output().FillVectorVar(cand_trmean_body,   c.trMeanBody);
    output().FillVectorVar(cand_intpeak,       c.intPeak);
    output().FillVectorVar(cand_intpeak_rr,    c.intPeakRR);
    output().FillVectorVar(cand_ar_n5,         c.arN[0]);
    output().FillVectorVar(cand_ar_n10,        c.arN[1]);
    output().FillVectorVar(cand_ar_n20,        c.arN[2]);
    output().FillVectorVar(cand_ar_nmichel5,   c.arNMichel[0]);
    output().FillVectorVar(cand_ar_nmichel10,  c.arNMichel[1]);
    output().FillVectorVar(cand_ar_nmichel20,  c.arNMichel[2]);
    output().FillVectorVar(cand_ar_michel5,    c.arMichel[0]);
    output().FillVectorVar(cand_ar_michel10,   c.arMichel[1]);
    output().FillVectorVar(cand_ar_michel20,   c.arMichel[2]);
    output().FillVectorVar(cand_ar_charge5,    c.arCharge[0]);
    output().FillVectorVar(cand_ar_charge10,   c.arCharge[1]);
    output().FillVectorVar(cand_ar_charge20,   c.arCharge[2]);
    output().FillVectorVar(cand_as_n5,         c.asN5);
    output().FillVectorVar(cand_as_n10,        c.asN10);
    output().FillVectorVar(cand_as_charge5,    c.asCharge5);
    output().FillVectorVar(cand_as_charge10,   c.asCharge10);
    output().FillVectorVar(cand_qcal_stop,     c.qcalStop);
    output().FillVectorVar(cand_qcal_start,    c.qcalStart);
    output().FillVectorVar(cand_ecal_stop,     c.ecalStop);
    output().FillVectorVar(cand_ecal_start,    c.ecalStart);
    output().FillVectorVar(cand_k_n,           c.kN);
    output().FillVectorVar(cand_k_istrack,     c.kIsTrack);
    output().FillVectorVar(cand_k_dedx,        c.kDEdx);
    output().FillVectorVar(cand_k_length,      c.kLength);
    output().FillVectorVar(cand_ndau_trk,      c.nDauTrk);
    output().FillVectorVar(cand_ndau_shw,      c.nDauShw);
    output().FillVectorVar(cand_dau_nearstop,  c.dauNearStop);
    output().FillVectorVar(cand_dau_maxmichel, c.dauMaxMichel);
    output().FillVectorVar(cand_vc_dist,       c.vcDist);
    output().FillVectorVar(cand_vc_cover,      c.vcCover);
    output().FillVectorVar(cand_vc_maxgap,     c.vcMaxGap);
    output().FillVectorVar(cand_lk_s_dv,       c.lkSdV);
    output().FillVectorVar(cand_lk_s_de,       c.lkSdE);
    output().FillVectorVar(cand_lk_s_len,      c.lkSLen);
    output().FillVectorVar(cand_lk_s_dedx,     c.lkSdEdx);
    output().FillVectorVar(cand_lk_p_dv,       c.lkPdV);
    output().FillVectorVar(cand_lk_p_de,       c.lkPdE);
    output().FillVectorVar(cand_dstart_v,      c.dStartV);
    output().FillVectorVar(cand_dstop_v,       c.dStopV);
    output().FillVectorVar(cand_lkt_s_dv,      c.lktSdV);
    output().FillVectorVar(cand_lkt_s_de,      c.lktSdE);
    output().FillVectorVar(cand_lkt_p_dv,      c.lktPdV);
    output().FillVectorVar(cand_lkt_p_de,      c.lktPdE);
    output().FillVectorVar(cand_dstart_tv,     c.dStartTV);
    output().FillVectorVar(cand_dstop_tv,      c.dStopTV);
    output().FillVectorVar(cand_sh_nsp,        c.shNSP);
    output().FillVectorVar(cand_sh_lin,        c.shLin);
    output().FillVectorVar(cand_sh_lencore,    c.shLenCore);
    output().FillVectorVar(cand_sh_lenbragg,   c.shLenBragg);
    output().FillVectorVar(cand_sh_prange_core,c.shPRangeCore);
    output().FillVectorVar(cand_truepdg,          c.tPDG);
    output().FillVectorVar(cand_trueparentpdg,    c.tParentPDG);
    output().FillVectorVar(cand_trueproc,    c.tProcStart);
    output().FillVectorVar(cand_trueorigin,       c.tOrigin);
    output().FillVectorVar(cand_truefrombeam,     c.tFromBeam);
    output().FillVectorVar(cand_truesignal,       c.tSignal);
    output().FillVectorVar(cand_truesignalmuon,   c.tSignalMuon);
    output().FillVectorVar(cand_truekendmom,      c.tKMomEnd);
    output().FillVectorVar(cand_truekorigin,      c.tKOrigin);
    output().FillVectorVar(cand_truepur,          c.tPur);
    output().FillVectorVar(cand_trueeff,          c.tEff);
    output().FillVectorVar(cand_truelength,       c.tLength);
    output().FillMatrixVarFromArray(cand_trueend, c.tEnd, 3);
    output().FillVectorVar(cand_truemom,          c.tMom);
    output().FillVectorVar(cand_truevtxerr,       c.tVtxErr);
    output().FillVectorVar(cand_truelk_s_isk,     c.tLkSIsK);
    output().FillVectorVar(cand_k_truek,          c.kTrueK);
    output().FillVectorVar(cand_k_truepur,        c.kTruePur);
    output().FillVectorVar(cand_k_trueeff,        c.kTrueEff);
    output().FillVectorVar(cand_truek_length,     c.tKLength);
    output().FillVectorVar(cand_fm_n,             c.fmN);
    output().FillVectorVar(cand_fm_parentdist,    c.fmParentDist);
    output().FillVectorVar(cand_fmc_angmax, c.fmc.angMax);
    output().FillVectorVar(cand_fmc_angmax_rr, c.fmc.angMaxRR);
    output().FillVectorVar(cand_fmc_prevdist, c.fmc.prevDist);
    output().FillVectorVar(cand_fmc_prevangle, c.fmc.prevAngle);
    output().FillVectorVar(cand_fmc_prevlength, c.fmc.prevLength);
    output().FillVectorVar(cand_fmc_prevtruesame, c.fmc.prevTrueSame);
    output().FillVectorVar(cand_fmk_angmax, c.fmk.angMax);
    output().FillVectorVar(cand_fmk_angmax_rr, c.fmk.angMaxRR);
    output().FillVectorVar(cand_fmk_prevdist, c.fmk.prevDist);
    output().FillVectorVar(cand_fmk_prevangle, c.fmk.prevAngle);
    output().FillVectorVar(cand_fmk_prevlength, c.fmk.prevLength);
    output().FillVectorVar(cand_fmk_prevtruesame, c.fmk.prevTrueSame);
    output().FillVectorVar(cand_fmc_farbeam, c.fmc.farBeam);
    output().FillVectorVar(cand_fmc_farvtx, c.fmc.farVtx);
    output().FillVectorVar(cand_fmc_prevtruepdg, c.fmc.prevTruePDG);
    output().FillVectorVar(cand_fmc_prevtrueismother, c.fmc.prevTrueIsMother);
    output().FillVectorVar(cand_fmc_prevchi2k, c.fmc.prevChi2K);
    output().FillVectorVar(cand_fmc_prevdedx, c.fmc.prevdEdx);
    output().FillVectorVar(cand_fmc_farn5, c.fmc.farN5);
    output().FillVectorVar(cand_fmc_farn10, c.fmc.farN10);
    output().FillVectorVar(cand_fmc_farhits10, c.fmc.farHits10);
    output().FillVectorVar(cand_fmc_jnhits5, c.fmc.jnHits[0]); output().FillVectorVar(cand_fmc_jnhits10, c.fmc.jnHits[1]); output().FillVectorVar(cand_fmc_jnhits20, c.fmc.jnHits[2]);
    output().FillVectorVar(cand_fmc_jncharge5, c.fmc.jnCharge[0]); output().FillVectorVar(cand_fmc_jncharge10, c.fmc.jnCharge[1]); output().FillVectorVar(cand_fmc_jncharge20, c.fmc.jnCharge[2]);
    output().FillVectorVar(cand_fmc_jnem10, c.fmc.jnEM10); output().FillVectorVar(cand_fmc_fardedx, c.fmc.fardEdx);
    output().FillVectorVar(cand_fmc_prevtrmean, c.fmc.prevTrMean); output().FillVectorVar(cand_fmc_prevcnnem, c.fmc.prevCnnEM);
    output().FillVectorVar(cand_fmc_previstrack, c.fmc.prevIsTrack); output().FillVectorVar(cand_fmc_prevfarfaces, c.fmc.prevFarFaces);
    output().FillVectorVar(cand_fmc_farnhip5, c.fmc.farNHIP5); output().FillVectorVar(cand_fmc_farnshw10, c.fmc.farNShw10); output().FillVectorVar(cand_fmc_faronbody, c.fmc.farOnBody);
    output().FillVectorVar(cand_fmc_farn5c, c.fmc.farN5c); output().FillVectorVar(cand_fmc_farn10c, c.fmc.farN10c); output().FillVectorVar(cand_fmc_farnshw10c, c.fmc.farNShw10c);
    output().FillVectorVar(cand_fmc_farntrk5c, c.fmc.farNTrk5c); output().FillVectorVar(cand_fmc_inlength, c.fmc.inLength); output().FillVectorVar(cand_fmc_intrmean, c.fmc.inTrMean);
    output().FillVectorVar(cand_fmc_inangle, c.fmc.inAngle); output().FillVectorVar(cand_fmc_infaces, c.fmc.inFaces);
    output().FillVectorVar(cand_hseg_n, c.hSeg.n); output().FillVectorVar(cand_hseg_n5, c.hSeg.n5); output().FillVectorVar(cand_hseg_n10, c.hSeg.n10);
    output().FillVectorVar(cand_hseg_max, c.hSeg.max); output().FillVectorVar(cand_hseg_maxrr, c.hSeg.maxRR); output().FillVectorVar(cand_hseg_med, c.hSeg.med);
    output().FillVectorVar(cand_fmc_hseg_n, c.fmcSeg.n); output().FillVectorVar(cand_fmc_hseg_n5, c.fmcSeg.n5); output().FillVectorVar(cand_fmc_hseg_n10, c.fmcSeg.n10);
    output().FillVectorVar(cand_fmc_hseg_max, c.fmcSeg.max); output().FillVectorVar(cand_fmc_hseg_maxrr, c.fmcSeg.maxRR); output().FillVectorVar(cand_fmc_hseg_med, c.fmcSeg.med);
    output().FillVectorVar(cand_fmc_farz, c.fmc.farZ);
    output().FillVectorVar(cand_fmk_farbeam, c.fmk.farBeam);
    output().FillVectorVar(cand_fmk_farvtx, c.fmk.farVtx);
    output().FillVectorVar(cand_fmk_farz, c.fmk.farZ);
    output().FillVectorVar(cand_truek_angmax, c.tKScat.angMax);
    output().FillVectorVar(cand_truek_keatmax, c.tKScat.keAtMax);
    output().FillVectorVar(cand_truek_ke0, c.tKScat.ke0);
    output().FillVectorVar(cand_truek_n10, c.tKScat.n10);
    output().FillVectorVar(cand_truek_n20, c.tKScat.n20);
    output().FillVectorVar(cand_truek_n30, c.tKScat.n30);
    output().FillVectorVar(cand_truek_ntrj, c.tKScat.nPts);
    output().FillVectorVar(cand_truekc_npieces, c.tKChain.nPieces);
    output().FillVectorVar(cand_truekc_nel20, c.tKChain.nEl20);
    output().FillVectorVar(cand_truekc_nel30, c.tKChain.nEl30);
    output().FillVectorVar(cand_truekc_nqe20, c.tKChain.nQE20);
    output().FillVectorVar(cand_truekc_nqe30, c.tKChain.nQE30);
    output().FillVectorVar(cand_truekc_nel20low, c.tKChain.nEl20Low);
    output().FillVectorVar(cand_truekc_nqe20low, c.tKChain.nQE20Low);
    output().FillVectorVar(cand_truekc_maxisqe, c.tKChain.maxIsQE);
    output().FillVectorVar(cand_truekc_length, c.tKChain.length);
    output().FillVectorVar(cand_truekc_angmax, c.tKChain.angMax);
    output().FillVectorVar(cand_truekc_keatmax, c.tKChain.keAtMax);
    output().FillVectorVar(cand_truekc_ke0, c.tKChain.ke0);
    output().FillVectorVar(cand_truekc_nhe, c.tKChain.nHE);
    output().FillVectorVar(cand_truekc_nhe5, c.tKChain.nHE5);
    output().FillVectorVar(cand_truekc_nhe10, c.tKChain.nHE10);
    output().FillVectorVar(cand_truekc_nqe5, c.tKChain.nQE5);
    output().FillVectorVar(cand_truekc_nqe10, c.tKChain.nQE10);
    output().FillVectorVar(cand_truekc_ncs5, c.tKChain.nCS5);
    output().FillVectorVar(cand_truekc_heangmax, c.tKChain.heAngMax);
    output().FillVectorVar(cand_truekc_hekeatmax, c.tKChain.heKEAtMax);
    output().FillVectorVar(cand_truekc_trnel, c.tKChain.trNEl);
    output().FillVectorVar(cand_truekc_trninel, c.tKChain.trNInel);
    output().FillVectorVar(cand_truekc_triel, c.tKChain.trIEl);
    output().FillVectorVar(cand_truekc_triinel, c.tKChain.trIInel);
    output().FillVectorVar(cand_truekc_trok, c.tKChain.trOK);
    output().FillVectorVar(cand_fmc_truekchain, c.fmcTrueKChain);
    output().FillVectorVar(cand_fmc_dist, c.fmc.dist);
    output().FillVectorVar(cand_fmc_length, c.fmc.length);
    output().FillVectorVar(cand_fmc_chi2k, c.fmc.chi2K);
    output().FillVectorVar(cand_fmc_chi2p, c.fmc.chi2P);
    output().FillVectorVar(cand_fmc_chi2mu, c.fmc.chi2Mu);
    output().FillVectorVar(cand_fmc_dedx, c.fmc.dEdx);
    output().FillVectorVar(cand_fmc_istrack, c.fmc.isTrack);
    output().FillVectorVar(cand_fmc_isparent, c.fmc.isParent);
    output().FillVectorVar(cand_fmc_nhits, c.fmc.nHits);
    output().FillVectorVar(cand_fmc_truek, c.fmc.tTrueK);
    output().FillVectorVar(cand_fmc_truepdg, c.fmc.tPDG);
    output().FillVectorVar(cand_fmk_dist, c.fmk.dist);
    output().FillVectorVar(cand_fmk_length, c.fmk.length);
    output().FillVectorVar(cand_fmk_chi2k, c.fmk.chi2K);
    output().FillVectorVar(cand_fmk_chi2p, c.fmk.chi2P);
    output().FillVectorVar(cand_fmk_chi2mu, c.fmk.chi2Mu);
    output().FillVectorVar(cand_fmk_dedx, c.fmk.dEdx);
    output().FillVectorVar(cand_fmk_istrack, c.fmk.isTrack);
    output().FillVectorVar(cand_fmk_isparent, c.fmk.isParent);
    output().FillVectorVar(cand_fmk_nhits, c.fmk.nHits);
    output().FillVectorVar(cand_fmk_truek, c.fmk.tTrueK);
    output().FillVectorVar(cand_fmk_truepdg, c.fmk.tPDG);
    output().IncrementCounter(ncand);
  }
}

//********************************************************************
void secondaryKaonProductionXSAnalysis::FillToyVarsInMicroTrees(bool addBase){
//********************************************************************

  // Fill the common variables  (highland/src/highland2/baseAnalysis)
  if (addBase) baseAnalysis::FillToyVarsInMicroTreesBase(addBase);

  // Pesos del haz por toy para TODOS los eventos guardados (15-dic-2026). highland solo calcula los pesos (weight_syst,
  // weight_corr) de los eventos que pasan una rama entera (AnalysisLoop::FinalizeSelection exige SuccessfulBranch > -1),
  // pero en la medida B el denominador son todas las partículas del haz y el ajuste usa el penúltimo nivel. Estos pesos
  // solo dependen de la partícula del haz (no de la selección ni de su SystBox): se calculan aquí con la variación del
  // toy actual. Componentes: 0 eficiencia de identificación del haz, 1 composición, 2 momento. Peso 1 si el peso no está
  // encendido en la configuración actual o en datos.
  if(!_beamWeightsAllEvents)return;
  const Int_t idx[3] = {kBeamPIDEfficiency, kBeamPartWeight, kBeamMomWeight};
  ConfigurationBase* cf = conf().GetCurrentConfiguration();
  const std::vector<Int_t>& en = cf->GetEnabledEventWeights();
  ToyExperiment* toy = NULL;   // la configuración por defecto no tiene toys
  if(!en.empty() && GetEvent().GetIsMC()){
    const std::vector<ToyExperiment*>& toys = cf->GetToyMaker().GetToyExperiments();
    if(conf().GetToyIndex() >= 0 && conf().GetToyIndex() < (int)toys.size())toy = toys[conf().GetToyIndex()];
  }
  for(int k = 0; k < 3; k++){
    Float_t wc = 1, ws = 1;
    if(GetEvent().GetIsMC() && toy && std::find(en.begin(), en.end(), idx[k]) != en.end()){
      EventWeightBase* w = eweight().GetEventWeight(idx[k]);
      if(w && w->IsEnabled()){
        const Weight_h wh = w->ComputeWeight(*toy, GetEvent(), box());
        wc = wh.Correction; ws = wh.Systematic;
      }
    }
    output().FillToyVectorVar(beamw_corr, wc, k);
    output().FillToyVectorVar(beamw_syst, ws, k);
  }
}

//********************************************************************
void secondaryKaonProductionXSAnalysis::FillTruthTree(){
//********************************************************************

  // Fill the "truth" tree

  if(!output().HasTree(OutputManager::truth))return;

  output().SetCurrentTree(OutputManager::truth);

  // Loop over all true particles
  std::vector<AnaTrueParticleB*> trueParts = GetSpill().TrueParticles;
  for(std::vector<AnaTrueParticleB*>::iterator it = trueParts.begin(); it!=trueParts.end(); it++) {
    AnaTrueParticlePD& part = *static_cast<AnaTrueParticlePD*>(*it);

    // Check if this particle needs to be saved in the truth tree
    if (!CheckFillTruthTree(&part)) continue;

    // Initialize the truth tree. We must do that for each saved particle since several entries may correspond to the same spill
    output().InitializeTree(OutputManager::truth);

    // accumulated cut levels to compute efficiencies. This is taken directly from the AnaTrueObject
    Int_t accumLevel=0;  
    for(std::vector<SelectionBase*>::iterator itf = sel().GetSelections().begin(); itf != sel().GetSelections().end(); itf++){
      if(!(*itf)->IsEnabled())continue;

      Int_t isel = (*itf)->GetEnabledIndex();

      for(UInt_t ibranch=0;ibranch<(*itf)->GetNBranches();ibranch++){
        if(part.AccumLevel.size()>0) accumLevel = part.AccumLevel[isel][ibranch];
        if(sel().GetNEnabledSelections()>1){
          if(sel().GetNMaxBranches()>1)
            output().FillMatrixVar(accum_level, accumLevel, isel, ibranch);
          else
            output().FillVectorVar(accum_level, accumLevel, isel);
        }
        else{
          if (sel().GetNMaxBranches()>1)
            output().FillVectorVar(accum_level, accumLevel, ibranch);
          else
            output().FillVar(accum_level, accumLevel);
        }
      }
    }

    // Reset the categories for the current track
    cat().ResetCurrentCategories();

    // Call the derive classes functions, that also fills the categories
    FillTruthTree(part);

    // Fill the truth tree provided the true codes for color drawing
    std::map< std::string, TrackCategoryDefinition* >::iterator its;
    Int_t categ_index = AnalysisAlgorithm::firstCategory;
    for(its=cat().GetCategories().begin();its!=cat().GetCategories().end();its++, categ_index++ ){
      std::string categ_name = its->first;
      TrackCategoryDefinition& categ = *(its->second);
      if(categ.IsMultiType()){
        for(unsigned int i=0;i<categ.GetNTypes();i++)
           output().FillVectorVar(categ_index, (int)cat().CheckCategoryType(categ_name,i),i);
      }
      else if(!categ.IsObject()) output().FillVar(categ_index, cat().GetCode(categ_name));
    }

    // Fill the tree
    output().GetTree(OutputManager::truth)->Fill();
  }
  _fullLevel.clear();   // es de este spill
  _beamEv = BeamEvVars();
}

//********************************************************************
int secondaryKaonProductionXSAnalysis::BeamSpecies(const std::vector<int>& pdgs){
//********************************************************************

  bool emupi = false, k = false, p = false;
  for(int pdg : pdgs){
    const int a = std::abs(pdg);
    if(a == 11 || a == 13 || a == 211)emupi = true;
    else if(a == 321)k = true;
    else if(a == 2212)p = true;
  }
  const int n = emupi + k + p;
  if(n == 0)return -1;
  if(n > 1)return 3;
  return emupi ? 0 : (k ? 1 : 2);
}

//********************************************************************
bool secondaryKaonProductionXSAnalysis::IsTrueMuFromKaonAtRest(const AnaTrueParticleB* t){
//********************************************************************

  if(!t || t->PDG != -13 || t->ProcessStart != AnaTrueParticleB::Decay)return false;   // filtro rápido antes del mapa
  std::map<int, AnaTrueParticleB*> byID;
  for(AnaTrueParticleB* x : GetSpill().TrueParticles)byID[x->ID] = x;
  return muCandUtils::IsSignalMuon(t, byID);
}

//********************************************************************
bool secondaryKaonProductionXSAnalysis::CheckFillTruthTree(const AnaTrueParticlePD* part){
//********************************************************************

  return IsTrueMuFromKaonAtRest(part);
}

//********************************************************************
void secondaryKaonProductionXSAnalysis::FillTruthTree(const AnaTrueParticlePD& part){
//********************************************************************

  // Event variables
  output().FillVar(run,    GetSpill().EventInfo->Run);
  output().FillVar(subrun, GetSpill().EventInfo->SubRun);
  output().FillVar(evt,    GetSpill().EventInfo->Event);

  if(_FillBeamInstrumentationInfo)
    standardPDTree::FillStandardVariables_BeamInstrumentationTrue(output(), GetSpill().Beam);

  std::map<int, AnaTrueParticleB*> byID;
  for(AnaTrueParticleB* t : GetSpill().TrueParticles)byID[t->ID] = t;
  const AnaBeamPD* beam = static_cast<AnaBeamPD*>(GetSpill().Beam);
  const AnaTrueParticleB* beamTrue = (beam && beam->BeamParticle) ? static_cast<AnaTrueParticleB*>(beam->BeamParticle->TrueObject) : nullptr;

  output().FillVar(truemu_korigin, muCandUtils::KOrigin(&part, beamTrue, byID));
  { auto it = _fullLevel.find(part.ID);
    for(int ib = 0; ib < 2; ib++)output().FillVectorVar(truemu_level_full, it == _fullLevel.end() ? 0 : it->second[ib], ib); }
  output().FillVar(truemu_mom, (Float_t)(1000.*part.Momentum));
  auto ik = byID.find(part.ParentID);
  { float w[KaonProductionModels::kMaxModels]; for(float& x : w)x = 1;
    if(ik != byID.end() && ik->second->PDG == 321)KaonProductionModels::Instance().MultiplyKaonWeights(ik->second, byID, w);
    output().FillVectorVarFromArray(truemu_kmodel_w, w, KaonProductionModels::kMaxModels); }
  output().FillVar(truemu_kmomend, (Float_t)((ik != byID.end() && ik->second->PDG == 321) ? 1000.*ik->second->MomentumEnd : -1.));
  output().FillVectorVarFromArray(truemu_start, part.Position, 3);
  output().FillVectorVarFromArray(truemu_end,   part.PositionEnd, 3);
  output().FillVar(truemu_contained, (Int_t)(muCandUtils::DistToFaces(muCandUtils::V(part.Position)) > 0 &&
                                             muCandUtils::DistToFaces(muCandUtils::V(part.PositionEnd)) > 0));
  // la K madre y los PFParticles que la reconstruyen
  const AnaTrueParticleB* km = (ik != byID.end() && ik->second->PDG == 321) ? ik->second : nullptr;
  output().FillVar(truek_length, (Float_t)(km ? (muCandUtils::V(km->PositionEnd) - muCandUtils::V(km->Position)).Mag() : -1.));
  int nk = 0; const AnaParticlePD* bk = nullptr;
  if(km)for(AnaBunchC* bc : GetSpill().Bunches)for(AnaParticleB* pb : static_cast<AnaBunchB*>(bc)->Particles){
    const AnaParticlePD* q = static_cast<const AnaParticlePD*>(pb);
    const AnaTrueParticleB* qt = static_cast<const AnaTrueParticleB*>(q->TrueObject);
    if(!qt || qt->ID != km->ID)continue;
    nk++;
    if(!bk || q->TrueEff > bk->TrueEff)bk = q;
  }
  output().FillVar(truek_nreco, nk);
  output().FillVar(truek_besteff, (Float_t)(bk ? bk->TrueEff : -1.));
  output().FillVar(truek_bestpur, (Float_t)(bk ? bk->TruePur : -1.));
  float bl = -1; int bt = -1;
  if(bk){ bt = bk->Type == AnaParticlePD::kTrack; bl = bt ? bk->Length : (!bk->ForcedTrack.empty() ? bk->ForcedTrack[0].Length : -1.f); }
  output().FillVar(truek_bestlength, bl);
  output().FillVar(truek_bestistrack, bt);
  { const muCandUtils::TrueScat ts = km ? muCandUtils::TrueScatter(km) : muCandUtils::TrueScat();
    output().FillVar(truek_angmax, ts.angMax); output().FillVar(truek_keatmax, ts.keAtMax); output().FillVar(truek_ke0, ts.ke0);
    output().FillVar(truek_n10, ts.n10); output().FillVar(truek_n20, ts.n20); output().FillVar(truek_n30, ts.n30); output().FillVar(truek_ntrj, ts.nPts); }
  { const muCandUtils::TrueKChainInfo kc = km ? muCandUtils::TrueKChain(km, byID) : muCandUtils::TrueKChainInfo();
    output().FillVar(truekc_npieces, kc.nPieces);
    output().FillVar(truekc_nel20, kc.nEl20);
    output().FillVar(truekc_nel30, kc.nEl30);
    output().FillVar(truekc_nqe20, kc.nQE20);
    output().FillVar(truekc_nqe30, kc.nQE30);
    output().FillVar(truekc_nel20low, kc.nEl20Low);
    output().FillVar(truekc_nqe20low, kc.nQE20Low);
    output().FillVar(truekc_maxisqe, kc.maxIsQE);
    output().FillVar(truekc_length, kc.length);
    output().FillVar(truekc_angmax, kc.angMax);
    output().FillVar(truekc_keatmax, kc.keAtMax);
    output().FillVar(truekc_ke0, kc.ke0);
    output().FillVar(truekc_nhe, kc.nHE);
    output().FillVar(truekc_nhe5, kc.nHE5);
    output().FillVar(truekc_nhe10, kc.nHE10);
    output().FillVar(truekc_nqe5, kc.nQE5);
    output().FillVar(truekc_nqe10, kc.nQE10);
    output().FillVar(truekc_ncs5, kc.nCS5);
    output().FillVar(truekc_heangmax, kc.heAngMax);
    output().FillVar(truekc_hekeatmax, kc.heKEAtMax);
    output().FillVar(truekc_trnel, kc.trNEl);
    output().FillVar(truekc_trninel, kc.trNInel);
    output().FillVar(truekc_triel, kc.trIEl);
    output().FillVar(truekc_triinel, kc.trIInel);
    output().FillVar(truekc_trok, kc.trOK);
    output().FillVectorVarFromArray(truekc_lent, kc.lenT, muCandUtils::TrueKChainInfo::kNT);
    output().FillVectorVarFromArray(truekc_heang, kc.heAng, muCandUtils::TrueKChainInfo::kNScat);
    output().FillVectorVarFromArray(truekc_heke, kc.heKE, muCandUtils::TrueKChainInfo::kNScat);
    output().FillVectorVarFromArray(truekc_qeang, kc.qeAng, muCandUtils::TrueKChainInfo::kNScat);
    output().FillVectorVarFromArray(truekc_qeke, kc.qeKE, muCandUtils::TrueKChainInfo::kNScat);
  }
  output().FillVar(hasslice, _beamEv.hasslice); output().FillVar(beam_quality_sce, _beamEv.quality);
  output().FillVectorVarFromArray(beam_reach, _beamEv.reach, 3);
}

//********************************************************************
std::vector<int> secondaryKaonProductionXSAnalysis::SavedCandidates() const{
//********************************************************************

  // solo la vista normal (la de la selección; ver ToyBoxMuCand::View)
  const ToyBoxMuCand& b = box();
  std::vector<int> idx;
  for(size_t i = 0; i < b.Candidates.size(); i++)if(b.View[i] == 0)idx.push_back(i);
  // solo hace falta ordenar si hay más que el máximo: primero los que llegan más lejos en su cadena
  if(idx.size() > secondaryKaonProductionXSAnalysisConstants::NMAXMUCANDIDATES){
    std::stable_sort(idx.begin(), idx.end(), [&b](int x, int y){ return b.Level[x] > b.Level[y]; });
    idx.resize(secondaryKaonProductionXSAnalysisConstants::NMAXMUCANDIDATES);
  }
  return idx;
}

//********************************************************************
int secondaryKaonProductionXSAnalysis::CandidateCategory(const muCandUtils::Candidate& c){
//********************************************************************

  if(c.tPDG == 0)return CATNOTRUTH;
  if(c.tSignalMuon){
    if(muCandUtils::IsSignalOf(muCandUtils::kMeasA, true, c.tKOrigin))return 1;   // A
    if(muCandUtils::IsSignalOf(muCandUtils::kMeasB, true, c.tKOrigin))return 2;   // B que no es A (secundaria, K del haz)
    return 3;                                                                      // C que no es B (pileup, cadena cortada)
  }
  if(std::abs(c.tPDG) == 211)return 211;
  if(std::abs(c.tPDG) == 2212)return 2212;
  if(std::abs(c.tPDG) == 13 && c.tOrigin == 2)return 13;
  if(std::abs(c.tPDG) == 11 || c.tPDG == 22)return 11;
  return CATOTHER;
}

//********************************************************************
int secondaryKaonProductionXSAnalysis::MeasurementCategory(const muCandUtils::Candidate& c, int measurement){
//********************************************************************

  const int code = CandidateCategory(c);
  if(c.tPDG == 0 || !c.tSignalMuon)return code;
  return muCandUtils::IsSignalOf(measurement, true, c.tKOrigin) ? 1 : 2;
}

//********************************************************************
void secondaryKaonProductionXSAnalysis::FillCategories(){
//********************************************************************

  // primario de la beam slice
  if(_FillBeamParticleInfo && box().MainTrack){
    anaUtils::FillCategories(&GetEvent(), box().MainTrack,""); // method in highland/src/highland2/highlandUtils
    kaonAnaUtils::FillBeamParticleOriginCategory(box().MainTrack);
    kaonAnaUtils::FillBeamParticleReducedCategory(box().MainTrack);
    if(_FillBeamParticleDaughtersInfo){
      int ndau = std::min(20,(int)box().MainTrack->Daughters.size());
      for(int i = 0; i < ndau; i++)
        anaUtils::FillObjectCategories(&GetEvent(), static_cast<AnaParticleB*>(box().MainTrack->Daughters[i]),"dau",1);
    }
  }

  // candidatos, en el mismo orden que los vectores cand_* (SavedCandidates). Las categorías por objeto se van
  // añadiendo en orden: la posición k de candmu corresponde a la posición k de cand_*
  const ToyBoxMuCand& b = box();
  for(int i : SavedCandidates()){
    AnaParticleB* p = const_cast<AnaParticlePD*>(b.Candidates[i].part);
    anaUtils::FillObjectCategories(&GetEvent(), p, "cand", 1);
    const int code = CandidateCategory(b.Candidates[i]);
    anaUtils::_categ->SetObjectCode("candmu", code, code == CATNOTRUTH ? CATNOTRUTH : CATOTHER, -1);
    const char* sigName[3] = {"candsigC", "candsigB", "candsigA"};
    for(int m = 0; m < 3; m++){
      const int cm = MeasurementCategory(b.Candidates[i], m);
      anaUtils::_categ->SetObjectCode(sigName[m], cm, cm == CATNOTRUTH ? CATNOTRUTH : CATOTHER, -1);
    }
  }

  // instrumentación del haz
  if(_FillBeamInstrumentationInfo){
    AnaParticleB* beamPart = static_cast<AnaBeam*>(GetSpill().Beam)->BeamParticle;
    if (beamPart)
      anaUtils::FillCategories(&GetEvent(), beamPart, "beam"); // method in highland/src/highland2/highlandUtils
  }
}

//********************************************************************
bool secondaryKaonProductionXSAnalysis::FinalizeConfiguration(){
//********************************************************************

  // This is called before FillMicroTrees(). Para el árbol truth: accum_level[rama] de cada mu+ de K+ en reposo =
  // 1 + nivel del mejor candidato emparejado con él en esa rama (0 si ninguno; un candidato de la otra población
  // cuenta como nivel 0 en esta rama). Solo la configuración por defecto.
  if(conf().GetCurrentConfigurationIndex() != ConfigurationManager::default_conf)
    return true;

  // best[vista][rama]: vista 0 la normal (la de la selección), 1 la completa (en los eventos normales, la misma)
  const ToyBoxMuCand& b = box();
  _fullLevel.clear();
  for(AnaTrueParticleB* t : GetSpill().TrueParticles){
    if(!IsTrueMuFromKaonAtRest(t))continue;
    int bestv[2][2] = {{-1, -1}, {-1, -1}};
    for(size_t i = 0; i < b.Candidates.size(); i++){
      const AnaParticlePD* p = b.Candidates[i].part;
      if(!p || !p->TrueObject || p->TrueObject->ID != t->ID)continue;
      const int pop = b.Population[i];
      for(int v = 0; v < 2; v++){
        if(b.View[i] != v && !(v == 1 && !b.FullDump))continue;
        bestv[v][pop] = std::max(bestv[v][pop], b.Level[i]);
        bestv[v][1 - pop] = std::max(bestv[v][1 - pop], 0);
      }
    }
    const int* best = bestv[0];
    for(int ib = 0; ib < 2; ib++)_fullLevel[t->ID][ib] = bestv[1][ib] >= 0 ? 1 + bestv[1][ib] : 0;
    if(t->AccumLevel.size() == 0)t->AccumLevel.resize(sel().GetNEnabledSelections());
    for(std::vector<SelectionBase*>::iterator it = sel().GetSelections().begin(); it != sel().GetSelections().end(); it++){
      if(!(*it)->IsEnabled())continue;
      const Int_t isel = (*it)->GetEnabledIndex();
      if(t->AccumLevel[isel].size() == 0)t->AccumLevel[isel].resize((*it)->GetNBranches());
      for(UInt_t ib = 0; ib < (*it)->GetNBranches() && ib < 2; ib++)
        t->AccumLevel[isel][ib] = best[ib] >= 0 ? 1 + best[ib] : 0;
    }
  }
  return true;
}
