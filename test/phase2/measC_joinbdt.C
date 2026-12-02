// Medida C (2-dic-2026): clasificador multivariable de la unión del extremo lejano de la K, quasi-elástico (señal) frente a
// vértice de producción, sobre el árbol de measC_join.C (outTree). BDT de TMVA en dos mitades (idx par / impar): cada unión se
// evalúa con el BDT que no la vio, así que la ROC y la AUC son honestas. Dos conjuntos de variables: sin las del haz (valen
// dentro y fuera de la beam slice) y con farvtx/farbeam (solo dentro tienen sentido; -1 fuera).
//
//   root -l -b -q 'test/phase2/measC_joinbdt.C+("measC_join_d01f_tree.root", 1)'
#include "TFile.h"
#include "TTree.h"
#include "TLeaf.h"
#include "TCut.h"
#include "TMVA/Factory.h"
#include "TMVA/DataLoader.h"
#include "TMVA/Reader.h"
#include "TMVA/Tools.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

int measC_joinbdt(const char* treeFile, int withBeam = 0, const char* outDir = "measC_joinbdt"){
  std::vector<std::string> vars = {"prevangle", "prevlength", "farn5", "farn10", "farhits10", "jnhits5", "jnhits10", "jnhits20",
                                   "jncharge5", "jncharge10", "jncharge20", "jnem10", "fardedx", "prevcnnem", "prevfarfaces",
                                   "farnshw10", "farnhip5"};
  if(withBeam){ vars.push_back("farvtx"); vars.push_back("farbeam"); }
  TFile f(treeFile); TTree* t = (TTree*)f.Get("join");
  if(!t){ printf("ERROR: sin árbol join en %s\n", treeFile); return 1; }
  TMVA::Tools::Instance();
  std::vector<double> score(t->GetEntries(), -99);
  for(int half = 0; half < 2; half++){
    const std::string name = std::string(outDir) + (withBeam ? "_beam" : "") + Form("_h%d", half);
    TFile fo((name + ".root").c_str(), "RECREATE");
    TMVA::Factory fac("bdt", &fo, "!V:Silent:!Color:!DrawProgressBar:AnalysisType=Classification");
    // entrena con la mitad half (idx % 2 == half) y prueba con la otra: se copian las dos mitades en árboles aparte
    const TString trn = Form("idx %% 2 == %d", half), tst = Form("idx %% 2 != %d", half);
    fo.cd(); TTree* tr = t->CopyTree(trn); TTree* ts = t->CopyTree(tst);
    TMVA::DataLoader dl2(name.c_str());
    for(auto& v : vars)dl2.AddVariable(v.c_str(), 'F');
    dl2.AddSignalTree(tr, 1., TMVA::Types::kTraining); dl2.AddBackgroundTree(tr, 1., TMVA::Types::kTraining);
    dl2.AddSignalTree(ts, 1., TMVA::Types::kTesting); dl2.AddBackgroundTree(ts, 1., TMVA::Types::kTesting);
    dl2.PrepareTrainingAndTestTree(TCut("qe == 1"), TCut("qe == 0"), "!V");
    fac.BookMethod(&dl2, TMVA::Types::kBDT, "BDT", "!H:!V:NTrees=200:MaxDepth=3:MinNodeSize=5%:BoostType=AdaBoost:AdaBoostBeta=0.3:nCuts=20");
    fac.TrainAllMethods();
    fo.Close();
    // evaluación de la otra mitad
    TMVA::Reader rd("!Color:Silent"); std::vector<float> buf(vars.size());
    for(size_t i = 0; i < vars.size(); i++)rd.AddVariable(vars[i].c_str(), &buf[i]);
    rd.BookMVA("BDT", (name + "/weights/bdt_BDT.weights.xml").c_str());
    std::vector<float> val(vars.size()); std::vector<Int_t> ival(vars.size()); Long64_t idx;
    t->ResetBranchAddresses();
    for(size_t i = 0; i < vars.size(); i++){
      TBranch* b = t->GetBranch(vars[i].c_str()); const std::string ty = b->GetLeaf(vars[i].c_str())->GetTypeName();
      if(ty == "Int_t")t->SetBranchAddress(vars[i].c_str(), &ival[i]); else t->SetBranchAddress(vars[i].c_str(), &val[i]); }
    t->SetBranchAddress("idx", &idx);
    for(Long64_t e = 0; e < t->GetEntries(); e++){
      t->GetEntry(e); if(idx % 2 == half)continue;
      for(size_t i = 0; i < vars.size(); i++){
        const std::string ty = t->GetBranch(vars[i].c_str())->GetLeaf(vars[i].c_str())->GetTypeName();
        buf[i] = ty == "Int_t" ? ival[i] : val[i]; }
      score[e] = rd.EvaluateMVA("BDT");
    }
    t->ResetBranchAddresses();
  }
  // ROC honesta con las puntuaciones de la otra mitad
  Int_t qe, pop; t->SetBranchAddress("qe", &qe); t->SetBranchAddress("pop", &pop);
  for(int pp = -1; pp < 2; pp++){
    std::vector<float> s, b;
    for(Long64_t e = 0; e < t->GetEntries(); e++){ t->GetEntry(e); if(pp >= 0 && pop != pp)continue; (qe ? s : b).push_back(score[e]); }
    double a = 0; for(float x : s)for(float y : b)a += x > y ? 1 : x == y ? 0.5 : 0; a /= double(s.size())*b.size();
    printf("%s: QE %zu, vértice %zu, AUC (validación cruzada) %.3f\n", pp < 0 ? "todas" : pp ? "fuera" : "dentro", s.size(), b.size(), a);
    if(pp >= 0)continue;
    std::vector<float> all = s; all.insert(all.end(), b.begin(), b.end()); std::sort(all.begin(), all.end());
    printf("  umbral | eff QE | pureza QE (de %.1f %%) | vértices que pasan\n", 100.*s.size()/(s.size() + b.size()));
    for(double q : {0.3, 0.5, 0.6, 0.7, 0.8}){ const float c = all[size_t(q*all.size())];
      int ns = 0, nb = 0; for(float x : s)ns += x > c; for(float x : b)nb += x > c;
      printf("  %6.3f | %5.1f %% | %5.1f %% | %d de %zu\n", c, 100.*ns/s.size(), 100.*ns/std::max(1, ns + nb), nb, b.size()); }
  }
  return 0;
}
