#include "LHETool.hh"

void LHETool::GetFromLHAPDF(int& nPDFWeights, std::vector<double>& PDFWeights, int id1, int id2, float x1, float x2, float scalePDF, int year){

#ifdef _CMSSW_
  std::string errorTypeCount = pdfset.errorType();
  size_t npar = std::count(errorTypeCount.begin(),errorTypeCount.end(),'+');
  nPDFWeights = npar;
  PDFWeights.resize(pdfset.size());
  std::fill(PDFWeights.begin(),PDFWeights.end(),0.0);
  double x1_cen = pdfs[0]->xfxQ(id1,x1,scalePDF);
  double x2_cen = pdfs[0]->xfxQ(id2,x2,scalePDF);
  double normweight = x1_cen*x2_cen;
  for(int i = 0; i < pdfset.size(); i++){
    double x1_imem = pdfs[i]->xfxQ(id1,x1,scalePDF);
    double x2_imem = pdfs[i]->xfxQ(id2,x2,scalePDF);
    PDFWeights[i] = x1_imem*x2_imem/normweight;
  }
#endif
 
}

// https://cms-pdmv.gitbook.io/project/mccontact/info-for-mc-production-for-ultra-legacy-campaigns-2016-2017-2018
// https://twiki.cern.ch/twiki/bin/view/Main/Bsm3gRun3PrivateMC
void LHETool::AddLHAPDF(int year)
{
#ifdef _CMSSW_
  // PreUL
  //if(year == 2016)
  //  pdfset = LHAPDF::getPDFSet("NNPDF30_lo_as_0130"); 
  //else
  //  pdfset = LHAPDF::getPDFSet("NNPDF31_nnlo_as_0118"); 
  // UL & Run3
  pdfset = LHAPDF::getPDFSet("NNPDF31_nnlo_as_0118_mc_hessian_pdfas");
  pdfs = pdfset.mkPDFs(); 
#endif
}

double LHETool::GetWeight(unsigned int nLHEPdfWeight, float* LHEPdfWeight, int Generator_id1, int Generator_id2, float Generator_x1, float Generator_x2, float Generator_scalePDF, int year, int updown, bool isHessian){
  if(updown == 0) return 1.;
  double mean = 1.;
  double err = 0.;
  int nPDFWeights = nLHEPdfWeight;
  std::vector<double> PDFWeights;

  if(nPDFWeights == 0){
#ifdef _CMSSW_
    GetFromLHAPDF(nPDFWeights,PDFWeights,Generator_id1,Generator_id2,Generator_x1,Generator_x2,Generator_scalePDF,year);
    isHessian = true;
#else
    return 1.;
#endif
  } else {
    if(!LHEPdfWeight) return 1.;
    PDFWeights.reserve(nPDFWeights);
    for(int i = 0; i < nPDFWeights; i++) { PDFWeights.push_back(LHEPdfWeight[i]); }
  }

  if(!isHessian){
    if(PDFWeights.size() < 101) return 1.;
    std::sort(PDFWeights.begin()+1, PDFWeights.begin()+101);
    const double w84 = PDFWeights[84];
    const double w16 = PDFWeights[16];
    mean = (w84 + w16) / 2.;
    err  = (w84 - w16) / 2.;
    if(!(mean > 0.)) return 1.;
  } else {
    if(PDFWeights.size() < 2) return 1.;
    mean = PDFWeights[0];
    if(!(mean > 0.)) return 1.;
    const size_t nEig = (PDFWeights.size() == 103) ? 101 : PDFWeights.size();
    double sum2 = 0.;
    for(size_t k = 1; k < nEig; ++k){
      const double d = PDFWeights[k] - mean;
      sum2 += d * d;
    }
    err = std::sqrt(sum2);
  }

  if(updown > 0)
    return 1. + err / mean;
  else if(updown < 0)
    return std::max(0., 1. - err / mean);
  else
    return 1.;
}


