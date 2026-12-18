#ifndef _DLUTILITY_H_
#define _DLUTILITY_H_

// dlUtility.h: drawing helpers of the unfolding macros (line, marker and font attributes, text, canvases with ratio panel,
// sPHENIX labels). From D. Lis's dijet unfolding code, reduced to the functions this chain calls.

#include <TCanvas.h>
#include <TEfficiency.h>
#include <TF1.h>
#include <TGraph.h>
#include <TGraphAsymmErrors.h>
#include <TGraphErrors.h>
#include <TH1.h>
#include <TH2.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TProfile.h>
#include <TROOT.h>
#include <TStyle.h>

#include <string>

namespace dlutility{

  inline void SetLineAtt(TH1 *h, Color_t color, float width, int style){
    h->SetLineColor(color);
    h->SetLineWidth(width);
    h->SetLineStyle(style);
  }
  inline void SetLineAtt(TF1 *h, Color_t color, float width, int style){
    h->SetLineColor(color);
    h->SetLineWidth(width);
    h->SetLineStyle(style);
  }

  inline void SetLineAtt(TLine *h, Color_t color, float width, int style){
    h->SetLineColor(color);
    h->SetLineWidth(width);
    h->SetLineStyle(style);
  }

  inline void SetLineAtt(TProfile *h, Color_t color, float width, int style){
    h->SetLineColor(color);
    h->SetLineWidth(width);
    h->SetLineStyle(style);
  }
  inline void SetLineAtt(TGraph *h, Color_t color, float width, int style){
    h->SetLineColor(color);
    h->SetLineWidth(width);
    h->SetLineStyle(style);
  }
  inline void SetLineAtt(TGraphErrors *h, Color_t color, float width, int style){
    h->SetLineColor(color);
    h->SetLineWidth(width);
    h->SetLineStyle(style);
  }

  inline void SetMarkerAtt(TProfile *h, Color_t color, float size, int style){
    h->SetMarkerColor(color);
    h->SetMarkerSize(size);
    h->SetMarkerStyle(style);
  }
       
  inline void SetMarkerAtt(TH1D *h, Color_t color, float size, int style){
    h->SetMarkerColor(color);
    h->SetMarkerSize(size);
    h->SetMarkerStyle(style);
  }
  inline void SetMarkerAtt(TGraph *h, Color_t color, float size, int style){
    h->SetMarkerColor(color);
    h->SetMarkerSize(size);
    h->SetMarkerStyle(style);
  }
  inline void SetMarkerAtt(TGraphErrors *h, Color_t color, float size, int style){
    h->SetMarkerColor(color);
    h->SetMarkerSize(size);
    h->SetMarkerStyle(style);
  }

  inline void SetLineAtt(TEfficiency *h, Color_t color, float width, int style){
    h->SetLineColor(color);
    h->SetLineWidth(width);
    h->SetLineStyle(style);
  }

  inline void SetMarkerAtt(TEfficiency *h, Color_t color, float size, int style){
    h->SetMarkerColor(color);
    h->SetMarkerSize(size);
    h->SetMarkerStyle(style);
  }

  inline void SetyjPadStyle(){
    //gStyle->SetCanvasPreferGL(0);
    gStyle->SetPaperSize(20,26);
    gStyle->SetPadTopMargin(0.07);
    gStyle->SetPadRightMargin(0.07);
    gStyle->SetPadBottomMargin(0.16);
    gStyle->SetPadLeftMargin(0.16);
    gStyle->SetPadTickX(1);
    gStyle->SetPadTickY(1);
  }

  //void SetHistTitleStyle(double titlesize=0.06, double titleoffset=0.04, double labelsize = 0.05, double labeloffset=0.01){
  //    gStyle->SetTitleSize( titlesize, "X" ); gStyle->SetTitleOffset(titleoffset, "X");
  //   gStyle->SetTitleSize( titlesize, "Y" ); gStyle->SetTitleOffset(titleoffset, "Y");
  //  gStyle->SetLabelSize( labelsize, "X" ); gStyle->SetLabelOffset(labeloffset, "X");
  // gStyle->SetLabelSize( labelsize, "Y" ); gStyle->SetLabelOffset(labeloffset, "Y");
  //}

  inline void drawText(const char *text, float xp, float yp, bool isRightAlign=false, int textColor=kBlack, double textSize=0.04, int textFont = 42, bool isNDC=true){
    // when textfont 42, textSize=0.04
    // when textfont 43, textSize=18
    TLatex *tex = new TLatex(xp,yp,text);
    tex->SetTextFont(textFont);
    //   if(bold)tex->SetTextFont(43);
    tex->SetTextSize(textSize);
    tex->SetTextColor(textColor);
    tex->SetLineWidth(1);
    if(isNDC) { tex->SetNDC();
}
    if(isRightAlign) { tex->SetTextAlign(31);
}
    tex->Draw();
  }

  inline void createCutCanvas(TCanvas*& canv,
			const Float_t y = 0.7,
			const Float_t leftMargin=0.17,
			const Float_t edge=0.05)

  {
    if (canv==nullptr) {
      return;
    }
    canv->Clear();

    TPad* pad1 = new TPad("padtop","",0.0,0.0, y,1.0);
    canv->cd();
    pad1->SetLeftMargin(leftMargin);
    pad1->SetRightMargin(edge);
    pad1->SetTopMargin(edge);
    pad1->SetBottomMargin(leftMargin);
    pad1->Draw();
    pad1->cd();
    pad1->SetNumber(1);
    TPad* pad2 = new TPad("padbottom","",y,0.0,1.0,1.0);
    canv->cd();
    pad2->Draw();
    pad2->cd();
    pad2->SetNumber(2);
    return;  
  }
  
  inline void ratioPanelCanvas(TCanvas*& canv,
			const Float_t divRatio=0.4,
			//const Float_t leftOffset=0.,
			//const Float_t bottomOffset=0.,
			const Float_t leftMargin=0.17,
			const Float_t bottomMargin=0.3,
			const Float_t edge=0.05) {
    if (canv==nullptr) {
      return;
    }
    canv->Clear();

    TPad* pad1 = new TPad("pad1","",0.0,divRatio,1.0,1.0);
    canv->cd();
    pad1->SetLeftMargin(leftMargin);
    pad1->SetRightMargin(edge);
    pad1->SetTopMargin(edge*2);
    pad1->SetBottomMargin(0);
    pad1->Draw();
    pad1->cd();
    pad1->SetNumber(1);

    TPad* pad2 = new TPad("pad2","",0.0,0.0,1.0,divRatio);
    canv->cd();
    pad2->SetLeftMargin(leftMargin);
    pad2->SetRightMargin(edge);
    pad2->SetTopMargin(0);
    pad2->SetBottomMargin(bottomMargin);
    pad2->Draw();
    pad2->cd();
    pad2->SetNumber(2);
  }

  inline void DrawSPHENIX(double xpos, double ypos, float size = 0.04, int ral = 0, int isBeam = 1, int horiz  = 0, int issim = 0, const std::string & simmc = "HIJING")
  {
    std::string sPHENIX_MARK = "#bf{#it{sPHENIX}} #it{Internal}";
    //std::string extratext = "#it{Internal}";

    double xpos_diff = 0.12;
    if (!horiz)
      {
	drawText(sPHENIX_MARK.c_str(), xpos,ypos, ral, kBlack, size);//, 0, kBlack, 22); 
	//	drawText(extratext.c_str(), xpos+xpos_diff,ypos);
	if (issim && isBeam) { drawText(Form("#bf{%s} Au+Au #sqrt{s_{NN}} = 200 GeV", simmc.c_str()),xpos,ypos - 0.05, ral, kBlack, size);
	} else if (isBeam) { drawText("Au+Au #sqrt{s_{NN}} = 200 GeV",xpos,ypos - size - 0.01, ral, kBlack, size);
	} else if (issim) { drawText(Form("%s", simmc.c_str()),xpos,ypos - size - 0.01, ral, kBlack, size);
	} else { drawText("Cosmics Running",xpos,ypos - 0.05, ral, kBlack, size);
}
      
      }
    else
      {
	drawText(sPHENIX_MARK.c_str(), xpos,ypos, ral, kBlack, size);//, ral, kBlack, 22); 
	//	drawText(extratext.c_str(), xpos+xpos_diff,ypos, ral, kBlack, size);
	if (isBeam) { drawText("Au+Au  #kern[-0.2]{#sqrt{s_{NN}}} = 200 GeV", 0.95,ypos, true, kBlack, size);
	} else { drawText("Cosmics Running",xpos + 2*xpos_diff ,ypos, ral, kBlack, size);
}
      }
  }

  inline void DrawSPHENIXpp(double xpos, double ypos, float size = 0.04, int ral = 0, int isBeam = 1, int horiz  = 0, int issim = 0, const std::string & simmc = "Pythia 8")
  {
    std::string sPHENIX_MARK = "#bf{#it{sPHENIX}}";
    std::string extratext = "#it{Internal}";
    if (issim) { extratext = "#it{Simulation}";
}
    std::string txt = sPHENIX_MARK + " " + extratext;
    double xpos_diff = 0.17;
    if (!horiz)
      {
	
	drawText(txt.c_str(), xpos,ypos, ral, kBlack, size);//, 0, kBlack, 22); 
	//if (issim && isBeam) drawText(Form("#bf{%s} p+p #kern[-0.2]{#sqrt{s_{NN}}} = 200 GeV", simmc.c_str()),xpos,ypos - 0.05);
	if (isBeam && !issim) { drawText("p+p #sqrt{s} = 200 GeV",xpos,ypos - 0.05, ral , kBlack, size);
	} else if (issim && isBeam) { drawText(Form("%s p+p #sqrt{s} = 200 GeV", simmc.c_str()),xpos,ypos - 0.05, ral, kBlack, size);
	} else { drawText("Cosmics Running",xpos,ypos - 0.05, ral, 0 , kBlack, size);
}
      
      }
    else
      {
	drawText(txt.c_str(), xpos,ypos, false, kBlack, size);//, 0, kBlack, 22); 
	if (isBeam) { drawText("p+p #sqrt{s} = 200 GeV", 1 - xpos,ypos, true, kBlack, size);
	} else { drawText("Cosmics Running",xpos + 2*xpos_diff ,ypos, ral, kBlack, size);
}
      }
  }

  inline void DrawSPHENIXppsize(double xpos, double ypos, float size = 0.04, int isBeam = 1, int horiz  = 0, int issim = 0, const std::string & simmc = "HIJING")
  {
    std::string sPHENIX_MARK = "#bf{#it{sPHENIX}}";
    std::string extratext = "#it{Internal}";
    if (issim) { extratext = " #kern[-0.1]{#it{Simulation}}";
}
    std::string txt = sPHENIX_MARK + " " + extratext;
    double xpos_diff = 0.17;
    if (!horiz)
      {
	drawText(txt.c_str(), xpos,ypos, false, kBlack, size); 
	//if (issim && isBeam) drawText(Form("#bf{%s} p+p #kern[-0.1]{#sqrt{s_{NN}}} = 200 GeV", simmc.c_str()),xpos,ypos - 0.05);
	if (isBeam && !issim) { drawText("p+p #kern[-0.2]{#sqrt{s}} = 200 GeV",xpos,ypos - 0.05, false, kBlack, size); 
	} else if (issim) { drawText(Form("%s  #kern[-0.2]{#sqrt{s}} = 200 GeV", simmc.c_str()),xpos,ypos - 0.05, false, kBlack, size); 
	} else { drawText("Cosmics Running",xpos,ypos - 0.05, false, kBlack, size); 
}
      
      }
    else
      {
	drawText(sPHENIX_MARK.c_str(), xpos,ypos, false, kBlack, size); //, 0, kBlack, 22); 
	drawText(extratext.c_str(), xpos+xpos_diff,ypos, false, kBlack, size); 
	if (isBeam) { drawText("p+p #kern[-0.2]{#sqrt{s}} = 200 GeV",xpos + 2*xpos_diff,ypos, false, kBlack, size); 
	} else { drawText("Cosmics Running",xpos + 2*xpos_diff ,ypos, false, kBlack, size); 
}
      }
  }

  inline void SetFont(TH1* h, int font, float size)
  {
    h->GetXaxis()->SetLabelFont(font);
    h->GetXaxis()->SetLabelSize(size);
    h->GetXaxis()->SetTitleFont(font);
    h->GetXaxis()->SetTitleSize(size);
    h->GetYaxis()->SetLabelFont(font);
    h->GetYaxis()->SetLabelSize(size);
    h->GetYaxis()->SetTitleFont(font);
    h->GetYaxis()->SetTitleSize(size);
  }
  inline void SetFont(TGraphErrors* h, int font, float size)
  {
    h->GetXaxis()->SetLabelFont(font);
    h->GetXaxis()->SetLabelSize(size);
    h->GetXaxis()->SetTitleFont(font);
    h->GetXaxis()->SetTitleSize(size);
    h->GetYaxis()->SetLabelFont(font);
    h->GetYaxis()->SetLabelSize(size);
    h->GetYaxis()->SetTitleFont(font);
    h->GetYaxis()->SetTitleSize(size);
  }
  inline void SetFont(TGraphAsymmErrors* h, int font, float size)
  {
    h->GetXaxis()->SetLabelFont(font);
    h->GetXaxis()->SetLabelSize(size);
    h->GetXaxis()->SetTitleFont(font);
    h->GetXaxis()->SetTitleSize(size);
    h->GetYaxis()->SetLabelFont(font);
    h->GetYaxis()->SetLabelSize(size);
    h->GetYaxis()->SetTitleFont(font);
    h->GetYaxis()->SetTitleSize(size);
  }

  inline void SetFont(TH1* h, int font, float sizex, float sizey, float slabelx, float slabely)
  {
    h->GetXaxis()->SetLabelFont(font);
    h->GetXaxis()->SetLabelSize(slabelx);
    h->GetXaxis()->SetTitleFont(font);
    h->GetXaxis()->SetTitleSize(sizex);
    h->GetYaxis()->SetLabelFont(font);
    h->GetYaxis()->SetLabelSize(slabely);
    h->GetYaxis()->SetTitleFont(font);
    h->GetYaxis()->SetTitleSize(sizey);
  }
  inline void SetFont(TGraphErrors* h, int font, float sizex, float sizey, float slabelx, float slabely)
  {
    h->GetXaxis()->SetLabelFont(font);
    h->GetXaxis()->SetLabelSize(slabelx);
    h->GetXaxis()->SetTitleFont(font);
    h->GetXaxis()->SetTitleSize(sizex);
    h->GetYaxis()->SetLabelFont(font);
    h->GetYaxis()->SetLabelSize(slabely);
    h->GetYaxis()->SetTitleFont(font);
    h->GetYaxis()->SetTitleSize(sizey);
  }
  inline void SetFont(TGraphAsymmErrors* h, int font, float sizex, float sizey, float slabelx, float slabely)
  {
    h->GetXaxis()->SetLabelFont(font);
    h->GetXaxis()->SetLabelSize(slabelx);
    h->GetXaxis()->SetTitleFont(font);
    h->GetXaxis()->SetTitleSize(sizex);
    h->GetYaxis()->SetLabelFont(font);
    h->GetYaxis()->SetLabelSize(slabely);
    h->GetYaxis()->SetTitleFont(font);
    h->GetYaxis()->SetTitleSize(sizey);
  }

  inline void SetFont(TProfile* h, int font, float size)
  {
    h->GetXaxis()->SetLabelFont(font);
    h->GetXaxis()->SetLabelSize(size);
    h->GetXaxis()->SetTitleFont(font);
    h->GetXaxis()->SetTitleSize(size);
    h->GetYaxis()->SetLabelFont(font);
    h->GetYaxis()->SetLabelSize(size);
    h->GetYaxis()->SetTitleFont(font);
    h->GetYaxis()->SetTitleSize(size);
  }

};

#endif
