// measB_run.C (15-dic-2026, fase 0.2 del plan): corre la medida B con la configuración de un fichero versionado
// (measB_nominal.cfg) en vez de ~20 argumentos posicionales y variables MEASB_* a mano.
//   - Lee el fichero (sección común + sección [p] del momento), aplica las variantes del tercer argumento
//     ("clave=valor,clave=valor"), copia en el log el fichero entero, las variantes, la configuración resultante y los
//     hashes de highland, highlandPD y la nota técnica (con "+cambios" si hay cambios sin commit), y llama a measB_data.C.
//   - measB_data.C no se toca (código congelado de B): esto es solo cómo se le pasan los valores.
//   cd claude/files/minitrees
//   root -l -b -q '<highlandPD>/test/phase2/measB_run.C+("<highlandPD>/test/phase2/measB_nominal.cfg", 6)'
//   root -l -b -q '<highlandPD>/test/phase2/measB_run.C+("<highlandPD>/test/phase2/measB_nominal.cfg", 7, "bkgMode=2")'
#include "measB_data.C"
#include "TSystem.h"
#include <fstream>
#include <sstream>
#include <map>
#include <string>
#include <cstdlib>

namespace mbrun {
  std::string Trim(const std::string& s){ const size_t a = s.find_first_not_of(" \t\r\n"); if(a == std::string::npos)return "";
    const size_t b = s.find_last_not_of(" \t\r\n"); return s.substr(a, b - a + 1); }
  std::string Hash(const std::string& dir){
    if(dir.empty() || gSystem->AccessPathName(dir.c_str()))return "(no está)";
    TString h = gSystem->GetFromPipe(Form("git -C %s rev-parse --short HEAD 2>/dev/null", dir.c_str()));
    TString d = gSystem->GetFromPipe(Form("git -C %s status --porcelain --untracked-files=no 2>/dev/null | head -1", dir.c_str()));
    return std::string(h.Data()) + (d.Length() ? "+cambios" : ""); }
}

int measB_run(const char* cfg, int pBeam, const char* overrides = ""){
  using namespace mbrun;
  std::ifstream in(cfg); if(!in){ printf("ERROR: no puedo abrir %s\n", cfg); return 1; }
  std::map<std::string, std::string> kv; std::string sec = "", line, text;
  const std::string want = std::to_string(pBeam); bool found = false;
  while(std::getline(in, line)){
    text += line + "\n";
    std::string l = line; const size_t c = l.find('#'); if(c != std::string::npos)l = l.substr(0, c); l = Trim(l);
    if(l.empty())continue;
    if(l[0] == '['){ sec = Trim(l.substr(1, l.find(']') - 1)); if(sec == want)found = true; continue; }
    const size_t e = l.find('='); if(e == std::string::npos){ printf("ERROR: línea sin '=' en %s: %s\n", cfg, line.c_str()); return 1; }
    if(sec.empty() || sec == want)kv[Trim(l.substr(0, e))] = Trim(l.substr(e + 1));
  }
  if(!found){ printf("ERROR: no hay sección [%d] en %s\n", pBeam, cfg); return 1; }
  // variantes
  std::stringstream ov(overrides); std::string item;
  while(std::getline(ov, item, ',')){ item = Trim(item); if(item.empty())continue; const size_t e = item.find('=');
    if(e == std::string::npos){ printf("ERROR: variante sin '=': %s\n", item.c_str()); return 1; }
    const std::string k = Trim(item.substr(0, e));
    if(!kv.count(k)){ printf("ERROR: la variante %s no es una clave del fichero\n", k.c_str()); return 1; }
    kv[k] = Trim(item.substr(e + 1)); }
  // claves obligatorias: todas las de measB_data
  const char* req[] = {"xs", "data", "weights", "cut", "weights2", "cut2", "kfoldRef", "blind", "speciesTrue", "piCut", "freeScale",
                       "bkgMode", "emCut", "zMu", "gapCut", "corrFile", "ccalUnits", "seed", "outRoot", "beamW", "toyOut", "beamComp"};
  for(const char* r : req)if(!kv.count(r)){ printf("ERROR: falta la clave %s en %s (sección común o [%d])\n", r, cfg, pBeam); return 1; }
  // entorno de measB_mock.C: solo las MEASB_* del fichero (vacío = sin definir; las heredadas del shell se quitan)
  for(const char* e : {"MEASB_SIGSHAPE", "MEASB_FREEWIDTH", "MEASB_FITLO", "MEASB_SMOOTHDEG", "MEASB_PDSHIFT", "MEASB_PDCATW", "MEASB_FITOUT"})unsetenv(e);
  for(auto& p : kv)if(p.first.rfind("MEASB_", 0) == 0 && !p.second.empty())setenv(p.first.c_str(), p.second.c_str(), 1);
  // cabecera del log
  const std::string hpd = gSystem->Getenv("HIGHLANDPDROOT") ? gSystem->Getenv("HIGHLANDPDROOT") : "";
  const std::string here = gSystem->DirName(gSystem->DirName(gSystem->DirName(__FILE__)));   // test/phase2/measB_run.C -> highlandPD
  const std::string hl = gSystem->Getenv("HIGHLANDROOT") ? gSystem->Getenv("HIGHLANDROOT") : here + "/../highland";
  const std::string home = gSystem->Getenv("HOME") ? gSystem->Getenv("HOME") : "";
  printf("==== measB_run: configuración %s, momento %d GeV/c, variantes \"%s\"\n", cfg, pBeam, overrides);
  printf("==== hashes: highland %s, highlandPD %s, nota técnica %s; directorio %s\n", Hash(hl).c_str(), Hash(here).c_str(),
         Hash(home + "/Documents/Work/DUNE/analysis/PDSP/claude/technote").c_str(), gSystem->WorkingDirectory());
  printf("==== fichero de configuración:\n%s==== fin del fichero\n==== configuración usada:\n", text.c_str());
  for(auto& p : kv)printf("  %s = %s\n", p.first.c_str(), p.second.c_str());
  printf("==== fin de la configuración\n");
  auto D = [&](const char* k){ return atof(kv[k].c_str()); };
  auto I = [&](const char* k){ return atoi(kv[k].c_str()); };
  auto S = [&](const char* k){ return kv[k].c_str(); };
  return measB_data(S("xs"), S("data"), S("weights"), D("cut"), S("weights2"), D("cut2"), S("kfoldRef"), I("blind"), I("speciesTrue"),
                    I("piCut"), I("freeScale"), I("bkgMode"), D("emCut"), D("zMu"), D("gapCut"), S("corrFile"), I("ccalUnits"), I("seed"),
                    S("outRoot"), I("beamW"), S("toyOut"), I("beamComp"));
}
