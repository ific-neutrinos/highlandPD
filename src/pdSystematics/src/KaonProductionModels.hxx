#ifndef KaonProductionModels_h
#define KaonProductionModels_h

// Pesos de producción de K+ por modelo hadrónico (28-nov-2026, notes/pesos_modelos.md).
//
// Para cada K+ producida en una interacción hadrónica (la primera de su cadena: la madre no es K+), el peso del modelo M
// es w = n_M / n_N, el cociente de K+ por colisión inelástica en argón entre M y el nominal N (QGSP_BERT de Geant4
// 10.6.p01, el de Prod4a), en el bin de la K+ (energía cinética T_K y cos theta_K respecto al proyectil), para el
// proyectil (pi+, pi-, p, n, K0L) a su energía cinética al interaccionar (MomentumEnd de la madre). Entre los puntos de la
// rejilla, n_M y n_N se interpolan por separado, linealmente en la energía del proyectil. Si el nominal tiene menos de
// kMinCount K en el bin (en los dos puntos de la rejilla), se usa la fila de T_K (todos los ángulos) y luego el total;
// desde el 30-nov el bin y la fila exigen kMinCount también en la tabla del modelo, y los modelos FTF puros se usan solo
// por encima de 3 GeV del proyectil, con transición lineal hasta 6 GeV y el nominal por debajo (como en una physics list).
// Peso del evento: producto sobre sus K+ producidas. Los pasos K+ -> K+ (quasi-elásticos), las K del haz, las de
// cadenas cortadas y los proyectiles sin tabla llevan peso 1.
//
// Tablas: pdSystematics/data/kaonProductionModels.root, hecho con test/phase2/kaon_model_tables.C desde la salida de
// kaonprod (nota técnica, tools/g4models). Si no está, todos los pesos son 1 (aviso una vez).

#include <map>
#include <string>
#include <vector>

class AnaTrueParticleB;
class TH3D;

class KaonProductionModels{
public:
  static const int kMaxModels = 10;
  static const int kMinCount = 20;
  /// FTF puro solo por encima de kFTFLow, con transición lineal hasta kFTFHigh (MeV; la de QGSP_BERT de la 10.6)
  static constexpr double kFTFLow = 3000., kFTFHigh = 6000.;

  static KaonProductionModels& Instance();

  bool Loaded() const { return _loaded; }
  int NModels() const { return (int)_models.size(); }
  const std::string& ModelName(int i) const { return _models[i]; }
  const std::string& Nominal() const { return _nominal; }
  /// "BERT,INCL,..." (para la documentación de las variables)
  std::string ModelList() const;

  /// La K+ que produjo la interacción hadrónica de la cadena de k (subiendo por los pasos K+ -> K+); nullptr si no hay
  /// (no es K+, K del haz, cadena cortada)
  static const AnaTrueParticleB* ProducedKaon(const AnaTrueParticleB* k, const std::map<int, AnaTrueParticleB*>& byID);

  /// Multiplica w[0..NModels-1] por los pesos de la K+ k (la de producción de su cadena)
  void MultiplyKaonWeights(const AnaTrueParticleB* k, const std::map<int, AnaTrueParticleB*>& byID, float* w) const;

  /// Pesos del evento: producto sobre las K+ producidas (cabezas de cadena) de todas las partículas true
  void EventWeights(const std::vector<AnaTrueParticleB*>& trueParts, float* w) const;

  /// Peso de un modelo para un proyectil (PDG), su energía cinética (MeV) y la K+ (T_K en MeV, cos theta_K)
  float Weight(int model, int projPDG, double tProj, double tK, double cosK) const;

private:
  KaonProductionModels();
  struct Table {
    std::vector<double> T;       // energía cinética del proyectil en la rejilla (MeV)
    std::vector<double> N;       // colisiones en cada punto
    TH3D* h = nullptr;           // x: índice del punto de la rejilla, y: T_K (MeV), z: cos theta_K; contenido: K+
  };
  const Table* Get(int model, int projPDG) const;
  // densidad (K por colisión) en el nivel de agrupación lev (0 bin, 1 fila de T_K, 2 total) en el punto i
  static double Count(const Table& t, int i, int lev, int iy, int iz);
  bool _loaded = false;
  std::vector<std::string> _models;
  std::vector<bool> _pureFTF;   // por modelo: FTF puro (FTFP sin BERT)
  std::string _nominal;
  std::map<std::string, std::map<int, Table>> _tab;   // modelo -> PDG del proyectil -> tabla
};

#endif
