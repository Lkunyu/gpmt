#include <iostream>
#include <vector>
#include "TROOT.h"
#include "TFile.h"
#include "TTree.h"
#include "TCanvas.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TApplication.h"
#include "TGClient.h"
#include "TGButton.h"
#include "TGFrame.h"
#include "TGLabel.h"
#include "TGNumberEntry.h"
#include "TRootEmbeddedCanvas.h"
#include "TPolyLine3D.h"
#include "TText.h"
#include "TString.h"
#include "TH3F.h"
#include "TH2F.h"
#include "TH1F.h"
#include "DetectorParams.h"

class AvalancheViewer : public TGMainFrame {
private:
    TFile* fFile;
    TTree* tElectrons;
    TTree* tIons;
    TTree* tSummary;

    TRootEmbeddedCanvas* fECanvas;
    TGNumberEntry* fShotEntry;
    TGLabel* fInfoLabel;
    TGCheckButton* fDrawIonCheck;

    int fMaxShots;
    std::vector<TObject*> fGarbage;

public:
    AvalancheViewer(const TGWindow* p, UInt_t w, UInt_t h, const char* filename);
    virtual ~AvalancheViewer();

    void DrawShot(int shotId);
    void OnNextClicked();
    void OnPrevClicked();
    void OnShotChanged();
    
    // ROOT dict macro
    ClassDef(AvalancheViewer, 0)
};

AvalancheViewer::AvalancheViewer(const TGWindow* p, UInt_t w, UInt_t h, const char* filename) 
    : TGMainFrame(p, w, h) {
    
    // Open ROOT file
    fFile = TFile::Open(filename, "READ");
    if (!fFile || fFile->IsZombie()) {
        std::cerr << "Error opening file: " << filename << std::endl;
        gApplication->Terminate();
    }

    tElectrons = (TTree*)fFile->Get("electron_endpoints");
    tIons = (TTree*)fFile->Get("ion_endpoints");
    tSummary = (TTree*)fFile->Get("shot_summary");

    if (!tSummary || !tElectrons) {
        std::cerr << "Required trees not found in file!" << std::endl;
        gApplication->Terminate();
    }

    fMaxShots = tSummary->GetEntries();

    // GUI Layout
    SetCleanup(kDeepCleanup);

    // Canvas frame (增大尺寸以容纳 4 个画板)
    fECanvas = new TRootEmbeddedCanvas("Ecanvas", this, 1100, 800);
    AddFrame(fECanvas, new TGLayoutHints(kLHintsExpandX | kLHintsExpandY, 5, 5, 5, 5));

    // Bottom control frame
    TGHorizontalFrame* hframe = new TGHorizontalFrame(this, 1100, 50);

    TGTextButton* btnPrev = new TGTextButton(hframe, " &Prev Shot ");
    btnPrev->Connect("Clicked()", "AvalancheViewer", this, "OnPrevClicked()");
    hframe->AddFrame(btnPrev, new TGLayoutHints(kLHintsCenterY | kLHintsLeft, 5, 5, 5, 5));

    TGLabel* lblShot = new TGLabel(hframe, " Selected Shot ID:");
    hframe->AddFrame(lblShot, new TGLayoutHints(kLHintsCenterY | kLHintsLeft, 15, 5, 5, 5));

    fShotEntry = new TGNumberEntry(hframe, 0, 6, -1, TGNumberFormat::kNESInteger, 
                                   TGNumberFormat::kNEAAnyNumber, 
                                   TGNumberFormat::kNELLimitMinMax, 0, fMaxShots - 1);
    fShotEntry->Connect("ValueSet(Long_t)", "AvalancheViewer", this, "OnShotChanged()");
    hframe->AddFrame(fShotEntry, new TGLayoutHints(kLHintsCenterY | kLHintsLeft, 5, 5, 5, 5));

    TGTextButton* btnNext = new TGTextButton(hframe, " &Next Shot ");
    btnNext->Connect("Clicked()", "AvalancheViewer", this, "OnNextClicked()");
    hframe->AddFrame(btnNext, new TGLayoutHints(kLHintsCenterY | kLHintsLeft, 5, 5, 5, 5));

    fDrawIonCheck = new TGCheckButton(hframe, "Draw Ion Tracks");
    fDrawIonCheck->SetState(kButtonUp); // 默认不勾选 (不画离子径迹)
    fDrawIonCheck->Connect("Clicked()", "AvalancheViewer", this, "OnShotChanged()");
    hframe->AddFrame(fDrawIonCheck, new TGLayoutHints(kLHintsCenterY | kLHintsLeft, 15, 5, 5, 5));

    fInfoLabel = new TGLabel(hframe, "Info: ");
    fInfoLabel->SetTextJustify(kTextLeft);
    hframe->AddFrame(fInfoLabel, new TGLayoutHints(kLHintsCenterY | kLHintsExpandX, 20, 5, 5, 5));

    TGTextButton* btnExit = new TGTextButton(hframe, "&Exit");
    btnExit->Connect("Clicked()", "TApplication", gApplication, "Terminate()");
    hframe->AddFrame(btnExit, new TGLayoutHints(kLHintsCenterY | kLHintsRight, 5, 5, 5, 5));

    AddFrame(hframe, new TGLayoutHints(kLHintsBottom | kLHintsExpandX, 5, 5, 5, 5));

    // Finish GUI
    SetWindowName("Garfield++ Advanced Avalanche Viewer");
    MapSubwindows();
    Resize(GetDefaultSize());
    MapWindow();

    gStyle->SetOptStat(0);
    gStyle->SetPalette(1); // 默认好看的彩虹色板
    
    // Draw initial shot
    DrawShot(0);
}

AvalancheViewer::~AvalancheViewer() {
    for(auto obj : fGarbage) delete obj;
    fGarbage.clear();

    if (fFile) {
        fFile->Close();
        delete fFile;
    }
}

void AvalancheViewer::OnNextClicked() {
    int current = fShotEntry->GetIntNumber();
    if (current < fMaxShots - 1) {
        fShotEntry->SetIntNumber(current + 1);
        DrawShot(current + 1);
    }
}

void AvalancheViewer::OnPrevClicked() {
    int current = fShotEntry->GetIntNumber();
    if (current > 0) {
        fShotEntry->SetIntNumber(current - 1);
        DrawShot(current - 1);
    }
}

void AvalancheViewer::OnShotChanged() {
    DrawShot(fShotEntry->GetIntNumber());
}

void AvalancheViewer::DrawShot(int targetShotId) {
    // 清理上一次画的对象，防止内存泄漏和坐标轴文字重叠
    for(auto obj : fGarbage) delete obj;
    fGarbage.clear();

    TCanvas* c = fECanvas->GetCanvas();
    c->Clear();
    c->Divide(3, 2); // 分为 6 个子图
    
    // 读取 Summary 数据
    int sumShotId, nElec, nIons, nAnode;
    tSummary->SetBranchAddress("shot_id", &sumShotId);
    tSummary->SetBranchAddress("n_electrons", &nElec);
    tSummary->SetBranchAddress("n_ions", &nIons);
    tSummary->SetBranchAddress("n_electrons_anode", &nAnode);
    
    tSummary->GetEntry(targetShotId);

    TString infoMsg = TString::Format("Shot %d | Electrons Total: %d (To Anode: %d) | Ions Total: %d", 
                                      targetShotId, nElec, nAnode, nIons);
    fInfoLabel->SetText(infoMsg);

    TString cutCond = TString::Format("shot_id==%d", targetShotId);

    // ===================================
    // 图1: 2D 漂移径迹图 (Tracks, X-Z 平面投影)
    // ===================================
    c->cd(1);
    gPad->SetMargin(0.15, 0.15, 0.15, 0.15);

    TH2F* frame2d = new TH2F(Form("frame2d_%d", targetShotId), 
                             "2D Drift Tracks (X-Z) (Red:e-, Blue:Ion);X (cm);Z (cm)",
                             10, -0.1, 0.1, 10, DetParams::z_min, DetParams::z_max + 0.05);
    fGarbage.push_back(frame2d);
    frame2d->SetStats(0);
    frame2d->Draw(); 

    // 读取电子
    int eShotId;
    double xs, ys, zs, xe, ye, ze;
    tElectrons->SetBranchAddress("shot_id", &eShotId);
    tElectrons->SetBranchAddress("x_start_cm", &xs);
    tElectrons->SetBranchAddress("z_start_cm", &zs);
    tElectrons->SetBranchAddress("x_end_cm", &xe);
    tElectrons->SetBranchAddress("z_end_cm", &ze);

    int stepE = (nElec > 2000) ? (nElec / 2000) : 1; // 智能降采样：避免线太多导致切换析构卡死
    if (stepE < 1) stepE = 1;
    int currentE = 0;

    for (int i = 0; i < tElectrons->GetEntries(); ++i) {
        tElectrons->GetEntry(i);
        if (eShotId == targetShotId) {
            currentE++;
            if (zs<0.03&&currentE % stepE != 0) continue; // 跳过不画

            TLine* l = new TLine(xs, zs, xe, ze);
            l->SetLineColor(kRed);
            l->SetLineWidth(1);
            l->Draw();
            fGarbage.push_back(l);
        }
    }

    // 读取离子
    if (tIons && fDrawIonCheck->IsOn()) {
        int iShotId;
        double ixs, izs, ixe, ize;
        tIons->SetBranchAddress("shot_id", &iShotId);
        tIons->SetBranchAddress("x_start_cm", &ixs);
        tIons->SetBranchAddress("z_start_cm", &izs);
        tIons->SetBranchAddress("x_end_cm", &ixe);
        tIons->SetBranchAddress("z_end_cm", &ize);

        int stepI = (nIons > 2000) ? (nIons / 2000) : 1;
        if (stepI < 1) stepI = 1;
        int currentI = 0;

        for (int i = 0; i < tIons->GetEntries(); ++i) {
            tIons->GetEntry(i);
            if (iShotId == targetShotId) {
                currentI++;
                if (currentI % stepI != 0) continue;

                TLine* l = new TLine(ixs, izs, ixe, ize);
                l->SetLineColor(kBlue);
                l->SetLineWidth(1);
                l->Draw();
                fGarbage.push_back(l);
            }
        }
    }

    // ===================================
    // 图2: 电子击中点 X-Y 二维浓度图
    // ===================================
    c->cd(2);
    gPad->SetMargin(0.12, 0.15, 0.12, 0.1);
    gPad->SetGrid();
    TH2F* hXY = new TH2F(Form("hXY_%d", targetShotId), 
                         "Electron Endpoints X-Y Proj;X (cm);Y (cm)", 
                         50, -0.1, 0.1, 50, -0.1, 0.1);
    fGarbage.push_back(hXY);
    tElectrons->Draw(Form("y_end_cm:x_end_cm>>hXY_%d", targetShotId), cutCond, "colz");

    // ===================================
    // 图3: 电子击中点 Z 轴一维分布图
    // ===================================
    c->cd(3);
    gPad->SetMargin(0.12, 0.1, 0.12, 0.1);
    gPad->SetGrid();
    TH1F* hZ = new TH1F(Form("hZ_%d", targetShotId), 
                        "Electron Endpoints Z array;Z (cm);Counts", 
                        100, DetParams::z_min, DetParams::z_max + 0.05);
    hZ->SetFillColor(kRed - 7);
    fGarbage.push_back(hZ);
    tElectrons->Draw(Form("z_end_cm>>hZ_%d", targetShotId), cutCond, "HIST");

    // ===================================
    // 图4: 离子击中点 X-Y 二维浓度图
    // ===================================
    c->cd(4);
    gPad->SetMargin(0.12, 0.15, 0.12, 0.1);
    gPad->SetGrid();
    if (tIons) {
        TH2F* hIonXY = new TH2F(Form("hIonXY_%d", targetShotId), 
                                "Ion Endpoints X-Y Proj;X (cm);Y (cm)", 
                                50, -0.1, 0.1, 50, -0.1, 0.1);
        fGarbage.push_back(hIonXY);
        tIons->Draw(Form("y_end_cm:x_end_cm>>hIonXY_%d", targetShotId), cutCond, "colz");
    }

    // ===================================
    // 图5: 离子击中点 Z 轴一维分布图
    // ===================================
    c->cd(5);
    gPad->SetMargin(0.12, 0.1, 0.12, 0.1);
    gPad->SetGrid();
    if (tIons) {
        TH1F* hIonZ = new TH1F(Form("hIonZ_%d", targetShotId), 
                               "Ion Endpoints Z array;Z (cm);Counts", 
                               100, DetParams::z_min, DetParams::z_max + 0.05);
        hIonZ->SetFillColor(kBlue - 7);
        fGarbage.push_back(hIonZ);
        tIons->Draw(Form("z_end_cm>>hIonZ_%d", targetShotId), cutCond, "HIST");
    }

    // ===================================
    // 图6: 电子 Status 分布图
    // ===================================
    c->cd(6);
    gPad->SetMargin(0.12, 0.1, 0.12, 0.1);
    gPad->SetGrid();
    TH1F* hStatus = new TH1F(Form("hStatus_%d", targetShotId), 
                             "Electron Status;Status Code;Counts", 
                             21, -10.5, 10.5);
    hStatus->SetFillColor(kGreen - 7);
    fGarbage.push_back(hStatus);
    tElectrons->Draw(Form("status>>hStatus_%d", targetShotId), cutCond, "HIST");

    c->Update();
}

void viewer(const char* filename = "build/avalanche_output.root") {
    new AvalancheViewer(gClient->GetRoot(), 1100, 800, filename);
}

#ifndef __CINT__
int main(int argc, char** argv) {
    TApplication app("AvalancheViewerApp", &argc, argv);
    const char* file = (argc > 1) ? argv[1] : "build/avalanche_output.root";
    viewer(file);
    app.Run();
    return 0;
}
#endif