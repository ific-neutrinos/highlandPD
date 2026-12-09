#define Calorimetry_C

#include "Calorimetry.hxx"
#include "Parameters.hxx"
#include "pdDataFiles.hxx"

//********************************************************************
Calorimetry::Calorimetry(const SpaceCharge& sce):_sce(sce){
//********************************************************************

  _h_norm = NULL;
  for(int i = 0; i < 3; i++)_h_XCal[i] = NULL;
  for(int i = 0; i < 3; i++)for(int j = 0; j < 2; j++)_h_YZCal[i][j] = NULL;

  //read data files and create correction histograms
  CreateNormHistogram();
  CreateXCalHistogram();
  CreateYZCalHistogram();

  _Efield  = ND::params().GetParameterD("pdUtils.Calorimetry.Efield");
  _ModBoxA = ND::params().GetParameterD("pdUtils.Calorimetry.ModBoxA");
  _ModBoxB = ND::params().GetParameterD("pdUtils.Calorimetry.ModBoxB");

  _Lifetime = ND::params().GetParameterI("pdUtils.Calorimetry.ElectronLifetime.MC"); //nominal is MC
  _Vdrift   = ND::params().GetParameterD("pdUtils.Calorimetry.Vdrift");
  _APAx     = ND::params().GetParameterD("pdUtils.Calorimetry.APAx");

  _CalAreaConstants[0] = ND::params().GetParameterD("pdUtils.Calorimetry.CalAreaConstant.Plane0");
  _CalAreaConstants[1] = ND::params().GetParameterD("pdUtils.Calorimetry.CalAreaConstant.Plane1");
  _CalAreaConstants[2] = ND::params().GetParameterD("pdUtils.Calorimetry.CalAreaConstant.Plane2");
}

//********************************************************************
Calorimetry::~Calorimetry(){
//********************************************************************

  delete _h_norm;
  for(int i = 0; i < 3; i++)delete _h_XCal[i];
  for(int i = 0; i < 3; i++)for(int j = 0; j < 2; j++)delete _h_YZCal[i][j];
}

//********************************************************************
CaloContext Calorimetry::NominalContext() const{
//********************************************************************

  CaloContext ctx;
  ctx.Lifetime = _Lifetime;
  ctx.ModBoxA  = _ModBoxA;
  ctx.ModBoxB  = _ModBoxB;
  ctx.SCE      = &_sce;
  ctx.SCEScale = SCEScaling();
  return ctx;
}

//********************************************************************
void Calorimetry::CreateNormHistogram(){
//********************************************************************

  std::string filename = pd::DataFile("pdUtils", ND::params().GetParameterS("pdUtils.Calorimetry.NormFile"));
  FILE* tf = fopen(filename.c_str(), "r");
  
  //check it exits
  if(!tf){
    std::cerr << "Calorimetry. Can't open file " << filename << std::endl;
    exit(1);
  }

  //normalization correction has a value for each plane
  _h_norm = new TH1F("hNorm","hNorm",3,0,3);

  //ignore header
  char line[100];
  fgets(line,100,tf);
  
  //get values
  double bin,norm,error,dummy;
  while(fscanf(tf, "%lf,%lf,%lf,%lf", &bin, &dummy, &norm, &error) == 4){
    _h_norm->SetBinContent(bin,norm);
    _h_norm->SetBinError(bin,error);
  }

  fclose(tf);
}

//********************************************************************
void Calorimetry::CreateXCalHistogram(){
//********************************************************************

  std::string filename = pd::DataFile("pdUtils", ND::params().GetParameterS("pdUtils.Calorimetry.XCalFile"));
  FILE* tf = fopen(filename.c_str(), "r");
  
  //check it exits
  if(!tf){
    std::cerr << "Calorimetry. Can't open file " << filename << std::endl;
    exit(1);
  }

  //ignore header
  char line[100];
  fgets(line,100,tf);
  
  //get values
  std::vector<double> x_vector[3], corr_vector[3], error_vector[3];
  for(int i = 0; i < 3; i++){
    x_vector[i].clear();
    corr_vector[i].clear();
    error_vector[i].clear();
  }
  double bin, corr, error, x, dummy1, dummy2;
  int plane;
  while(fscanf(tf, "%lf,%lf,%lf,%lf,%lf,%lf", &bin, &dummy1, &corr, &error, &x, &dummy2) == 6){
    plane = (int)bin/10000;
    x_vector[plane].push_back(x);    
    corr_vector[plane].push_back(corr);    
    error_vector[plane].push_back(error);    
  }

  //create histograms
  int nbins    = x_vector[0].size();
  double xmax  = x_vector[0].back();
  double xmin  = x_vector[0][0];
  double width = (xmax-xmin)/(nbins-1);

  for(int iplane = 0; iplane < 3; iplane++){
    std::stringstream ssi;
    ssi << iplane;
    _h_XCal[iplane] = new TH1F(("hXCal_plane"+ssi.str()+"").c_str(),
				("hXCal_plane"+ssi.str()+"").c_str(),
				nbins,xmin-width/2,xmax+width/2);
    for(int ibin = 0; ibin < (int)x_vector[iplane].size(); ibin++){
      _h_XCal[iplane]->SetBinContent(ibin+1,corr_vector[iplane][ibin]);
      _h_XCal[iplane]->SetBinError(ibin+1,error_vector[iplane][ibin]);
    }
  }    
  fclose(tf);
}

//********************************************************************
void Calorimetry::CreateYZCalHistogram(){
//********************************************************************

  std::string filename = pd::DataFile("pdUtils", ND::params().GetParameterS("pdUtils.Calorimetry.YZCalFile"));
  FILE* tf = fopen(filename.c_str(), "r");
  
  //check it exits
  if(!tf){
    std::cerr << "Calorimetry. Can't open file " << filename << std::endl;
    exit(1);
  }

  //ignore header
  char line[100];
  fgets(line,100,tf);

  //get histogram limits
  double ymin, ymax, zmin, zmax, ywidth, zwidth;
  ymin = zmin = ywidth = zwidth = 100;
  ymax = zmax = -100;

  double channel, corr, error, y, z, dummy;
  while(fscanf(tf, "%lf,%lf,%lf,%lf,%lf,%lf", &channel, &dummy, &corr, &error, &y, &z) == 6){
    if(y < ymin)ymin = y;
    if(y > ymax)ymax = y;
    if(z < zmin)zmin = z;
    if(z > zmax)zmax = z;
    if(ymax - ymin != 0 && ymax - ymin < ywidth)ywidth = ymax - ymin;
    if(zmax - zmin != 0 && zmax - zmin < zwidth)zwidth = zmax - zmin;
  }
  fclose(tf);

  //create histograms
  int nbinsy, nbinsz;
  nbinsy = (ymax-ymin)/ywidth + 1;
  nbinsz = (zmax-zmin)/zwidth + 1;
  
  for(int i = 0; i < 3; i++){
    for(int j = 0; j < 2; j++){
      std::stringstream ssi, ssj;
      ssi << i;
      ssj << j;
      _h_YZCal[i][j] = new TH2F(("hYZCal_plane"+ssi.str()+"_side"+ssj.str()+"").c_str(),
				 ("hYZCal_plane"+ssi.str()+"_side"+ssj.str()+"").c_str(),
				 nbinsz, zmin-zwidth/2, zmax+zwidth/2,
				 nbinsy, ymin-ywidth/2, ymax+ywidth/2);
    }
  }

  tf = fopen(filename.c_str(), "r");
  fgets(line,100,tf);
  int plane, side;
  while(fscanf(tf, "%lf,%lf,%lf,%lf,%lf,%lf", &channel, &dummy, &corr, &error, &y, &z) == 6){
    plane = channel/10000000;
    side = (channel - plane*10000000)/1000000;
    _h_YZCal[plane][side]->Fill(z,y,corr);
  }
  fclose(tf);    
}

//********************************************************************
double Calorimetry::GetLifetime(const AnaEventPD &event) const{
//********************************************************************

  int run = event.EventInfo->Run;

  if(run>10000)
    return ND::params().GetParameterI("pdUtils.Calorimetry.ElectronLifetime.MC");
  else{
    std::stringstream ssrun;
    ssrun << run;
    return ND::params().GetParameterI(("pdUtils.Calorimetry.ElectronLifetime.Run"+ssrun.str()+"").c_str());
  }
}

//********************************************************************
void Calorimetry::CalibratedQdx(AnaParticlePD* part) const {
//********************************************************************
  
  if(!part)return;
  for(int ihit = 0; ihit < (int)part->Hits[2].size(); ihit++)
    CalibratedQdx(part->Hits[2][ihit]);
}

//********************************************************************
void Calorimetry::CalibratedQdx(AnaHitPD &hit) const {
//********************************************************************
  
  //check plane ID
  if(hit.PlaneID < 0 || hit.PlaneID > 2){
    std::cerr << "Calorimetry::CalibratedQdx(). Wrong plane " << hit.PlaneID << std::endl;
    return;
  }

  //initialize dQdx value to dQdx non corrrected value value
  hit.dQdx = hit.dQdx_elife;

  //normalization correction

  //X correction
  ApplyXCalibration(hit);

  //YZ correction
  ApplyYZCalibration(hit);
}

//********************************************************************
void Calorimetry::ApplyNormalization(AnaHitPD &hit) const {
//********************************************************************

  if(!_h_norm){
    std::cerr << "Calorimetry. Normalization histogram does not exist" << std::endl;
    return;
  }

  hit.dQdx *= _h_norm->GetBinContent(hit.PlaneID); 
}

//********************************************************************
void Calorimetry::ApplyXCalibration(AnaHitPD &hit) const {
//********************************************************************

  for(int i = 0; i < 3; i++){
    if(!_h_XCal[i]){
      std::cerr << "Calorimetry. X calibration histogram does not exist" << std::endl;
      return;
    } 
  }

  int bin = _h_XCal[hit.PlaneID]->FindBin(hit.Position.X());
  hit.dQdx *= _h_XCal[hit.PlaneID]->GetBinContent(bin);
}

//********************************************************************
void Calorimetry::ApplyYZCalibration(AnaHitPD &hit) const {
//********************************************************************

  for(int i = 0; i < 3; i++){
    for(int j = 0; j < 2; j++){
      if(!_h_YZCal[i][j]){
	std::cerr << "Calorimetry. YZ calibration histogram does not exist" << std::endl;
	return;
      } 
    }
  }
  
  int side = (int)(hit.Position.X() > 0); 
  int bin  = _h_YZCal[hit.PlaneID][side]->FindBin(hit.Position.Z(),hit.Position.Y());
  hit.dQdx *= _h_YZCal[hit.PlaneID][side]->GetBinContent(bin);
}

//********************************************************************
double Calorimetry::GetLocalEfield(const AnaHitPD &hit, const CaloContext& ctx) const {
//********************************************************************

  // As CalibrationdEdXPDSP (duneprototypes): nominal field (detProp.Efield(), 0.4867 kV/cm) corrected with the offsets of
  // the SCE calibration map at the hit position. Checked hit by hit against the reconstruction (9-dic-2026,
  // test/phase2/dqdx_closure.C): the implied calibration constant is the one of the fcl to 1e-4 (MC) and 1e-3 (data).
  //the -1 is added ad hoc. I don't know the reason but there is a -1 difference wrt the larsoft calculation
  TVector3 offset = -1*(ctx.SCE->GetCalEfieldOffsets(hit.Position,hit.TPCid,ctx.SCEScale));
  return sqrt(pow(_Efield*(1+offset.X()),2) + pow(_Efield*offset.Y(),2) + pow(_Efield*offset.Z(),2));
}

//********************************************************************
void Calorimetry::ApplyRecombination(AnaHitPD &hit) const {
//********************************************************************

  ApplyRecombination(hit, NominalContext());
}

//********************************************************************
void Calorimetry::ApplyRecombination(AnaHitPD &hit, const CaloContext& ctx) const {
//********************************************************************

  // WARNING (9-dic-2026): the CalAreaConstants are the MC ones (plane 2: 1.0156e-3). The data reconstruction used
  // 1.038e-3 (pdune_sp_calorimetryalgdata, calorimetry_pdune.fcl). Recomputing dE/dx from dQdx in DATA with this class gives a
  // dE/dx ~2 % too high at MIP (more at high dE/dx), and with the ArgoNeuT ModBox it also undoes RecombinationDataCorrection.
  double dQdx_e = GetElectronsFromADCArea(hit.dQdx,hit.PlaneID); //electrons from ADC area
  double rho = 1.38877;                                          //LAr density in g/cm³
  double Wion = 1000./4.237e7;                                   //Wion in MeV/e
  double Efield = GetLocalEfield(hit, ctx);                      //kV/cm

  //calculate recombination factors
  double Beta = ctx.ModBoxB / (rho * Efield);
  double Alpha = ctx.ModBoxA;
  hit.dEdx = (exp(Beta * Wion * dQdx_e) - Alpha) / Beta;
}

//********************************************************************
void Calorimetry::ApplyRecombination(AnaParticlePD* part) const {
//********************************************************************

  ApplyRecombination(part, NominalContext());
}

//********************************************************************
void Calorimetry::ApplyRecombination(AnaParticlePD* part, const CaloContext& ctx) const {
//********************************************************************

  if(!part)return;
  if(part->Hits[2].empty())return;

  for(int ihit = 0; ihit < (int)part->Hits[2].size(); ihit++)
    ApplyRecombination(part->Hits[2][ihit], ctx);
}

//********************************************************************
double Calorimetry::GetNormalization(AnaHitPD &hit) const {
//********************************************************************

  if(!_h_norm){
    std::cerr << "Calorimetry. Normalization histogram does not exist" << std::endl;
    return 0.;
  }

  return _h_norm->GetBinContent(hit.PlaneID); 
}

//********************************************************************
double Calorimetry::GetXCalibration(AnaHitPD &hit) const {
//********************************************************************

  for(int i = 0; i < 3; i++){
    if(!_h_XCal[i]){
      std::cerr << "Calorimetry. X calibration histogram does not exist" << std::endl;
      return 0.;
    } 
  }

  int bin = _h_XCal[hit.PlaneID]->FindBin(hit.Position.X());
  return _h_XCal[hit.PlaneID]->GetBinContent(bin);
}

//********************************************************************
double Calorimetry::GetYZCalibration(AnaHitPD &hit) const {
//********************************************************************

  for(int i = 0; i < 3; i++){
    for(int j = 0; j < 2; j++){
      if(!_h_YZCal[i][j]){
	std::cerr << "Calorimetry. YZ calibration histogram does not exist" << std::endl;
	return 0.;
      } 
    }
  }
  
  int side = (int)(hit.Position.X() > 0); 
  int bin  = _h_YZCal[hit.PlaneID][side]->FindBin(hit.Position.Z(),hit.Position.Y());
  return _h_YZCal[hit.PlaneID][side]->GetBinContent(bin);
}

//********************************************************************
void Calorimetry::ApplySCECorrection(AnaParticlePD* part) const {
//********************************************************************

  ApplySCECorrection(part, NominalContext());
}

//********************************************************************
void Calorimetry::ApplySCECorrection(AnaHitPD &hit) const {
//********************************************************************

  ApplySCECorrection(hit, NominalContext());
}

//********************************************************************
void Calorimetry::ApplySCECorrection(AnaParticlePD* part, const CaloContext& ctx) const {
//********************************************************************

  if(!part)return;
  for(int ihit = 0; ihit < (int)part->Hits[2].size(); ihit++)
    ApplySCECorrection(part->Hits[2][ihit], ctx);
}

//********************************************************************
void Calorimetry::ApplySCECorrection(AnaHitPD &hit, const CaloContext& ctx) const {
//********************************************************************

  double charge = hit.dQdx_NoSCE * hit.Pitch_NoSCE;
  TVector3 hitpos = hit.Position_NoSCE;
  TVector3 hitdir = hit.Direction_NoSCE;
  
  //compute projection of YZ plane to wire width (Z direction for collection)
  double AngleToVert = 0; //only for collection plane, which is vertical. 
  double cosgamma = abs(sin(AngleToVert)*hitdir.Y() + cos(AngleToVert)*hitdir.Z());
  double pitch = 0.4792 / cosgamma; //collection wire pitch
  
  //correct pitch by SCE effect
  TVector3 dirProjection(hitpos.X()+pitch*hitdir.X(),hitpos.Y()+pitch*hitdir.Y(),hitpos.Z()+pitch*hitdir.Z());
  TVector3 dirOffset = ctx.SCE->GetCalPosOffsets(dirProjection, hit.TPCid, ctx.SCEScale);
  TVector3 posOffset = ctx.SCE->GetCalPosOffsets(hitpos, hit.TPCid, ctx.SCEScale);
  TVector3 dirCorrection(pitch*hitdir.X() - dirOffset.X() + posOffset.X(),
			 pitch*hitdir.Y() + dirOffset.Y() - posOffset.Y(),
			 pitch*hitdir.Z() + dirOffset.Z() - posOffset.Z());
  pitch = dirCorrection.Mag();
  hit.Pitch = pitch;
  hit.dQdx_SCE = charge / pitch;
}

//********************************************************************
void Calorimetry::ApplyLifetimeCorrection(AnaParticlePD* part) const {
//********************************************************************

  ApplyLifetimeCorrection(part, NominalContext());
}

//********************************************************************
void Calorimetry::ApplyLifetimeCorrection(AnaHitPD &hit) const {
//********************************************************************

  ApplyLifetimeCorrection(hit, NominalContext());
}

//********************************************************************
void Calorimetry::ApplyLifetimeCorrection(AnaParticlePD* part, const CaloContext& ctx) const {
//********************************************************************

  if(!part)return;
  for(int ihit = 0; ihit < (int)part->Hits[2].size(); ihit++)
    ApplyLifetimeCorrection(part->Hits[2][ihit], ctx);
}

//********************************************************************
void Calorimetry::ApplyLifetimeCorrection(AnaHitPD &hit, const CaloContext& ctx) const {
//********************************************************************

  double xcorr = exp((_APAx-abs(hit.Position.X()))/(ctx.Lifetime*_Vdrift));
  hit.dQdx_elife = hit.dQdx_SCE*xcorr;
}

//********************************************************************
void Calorimetry::UndoLifetimeCorrection(AnaParticlePD* part) const {
//********************************************************************

  UndoLifetimeCorrection(part, NominalContext());
}

//********************************************************************
void Calorimetry::UndoLifetimeCorrection(AnaHitPD &hit) const {
//********************************************************************

  UndoLifetimeCorrection(hit, NominalContext());
}

//********************************************************************
void Calorimetry::UndoLifetimeCorrection(AnaParticlePD* part, const CaloContext& ctx) const {
//********************************************************************

  if(!part)return;
  for(int ihit = 0; ihit < (int)part->Hits[2].size(); ihit++)
    UndoLifetimeCorrection(part->Hits[2][ihit], ctx);
}

//********************************************************************
void Calorimetry::UndoLifetimeCorrection(AnaHitPD &hit, const CaloContext& ctx) const {
//********************************************************************

  double xcorr = exp((_APAx-abs(hit.Position.X()))/(ctx.Lifetime*_Vdrift));
  hit.dQdx_SCE = hit.dQdx_elife/xcorr;
}
