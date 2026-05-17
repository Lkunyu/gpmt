#include <iostream>
#include <map>
#include <cmath>
#include "TFile.h"
#include "TTree.h"
#include "TCanvas.h"
#include "TH1F.h"
#include "TH2F.h"
#include "TStyle.h"
#include "TString.h"
#include "TLegend.h"
#include "DetectorParams.h"

// 用于存储每个Shot的统计信息
struct ShotStat {
    double start_x = 0;
    double start_y = 0;
    bool started = false;
    bool primary_recorded = false;
    double primary_xe = 0;
    double primary_ye = 0;
    double primary_ze = 0;
    int primary_status = 0;

    int n_anode = 0;
    int n_mesh = 0;
    int n_back = 0;
    int primary_pass_mesh = 0;
    int primary_hit_mesh = 0;
    int primary_to_anode = 0;
    double sum_x = 0;
    double sum_y = 0;
    double sum_x2 = 0;
    double sum_y2 = 0;

    int n_ions_back = 0; // 反馈到阴极的离子数
};

void analysis_stats(const char* filename = "build/avalanche_output.root") {
    TFile* fFile = TFile::Open(filename, "READ");
    if (!fFile || fFile->IsZombie()) {
        std::cerr << "错误: 无法打开文件 " << filename << std::endl;
        return;
    }

    TTree* tElectrons = (TTree*)fFile->Get("electron_endpoints");
    TTree* tIons = (TTree*)fFile->Get("ion_endpoints");
    TTree* tSummary = (TTree*)fFile->Get("shot_summary");

    if (!tSummary || !tElectrons) {
        std::cerr << "错误: 文件中没有找到预期的 TTree！" << std::endl;
        return;
    }

    // 1. 初始化变量和分支
    int sumShotId, nElec, nIons, nAnode;
    tSummary->SetBranchAddress("shot_id", &sumShotId);
    tSummary->SetBranchAddress("n_electrons", &nElec);
    tSummary->SetBranchAddress("n_ions", &nIons);
    tSummary->SetBranchAddress("n_electrons_anode", &nAnode);

    int eShotId, eStatus;
    double xs, ys, zs, ts, xe, ye, ze;
    char stopInterface[32];
    tElectrons->SetBranchAddress("shot_id", &eShotId);
    tElectrons->SetBranchAddress("status", &eStatus);
    tElectrons->SetBranchAddress("x_start_cm", &xs);
    tElectrons->SetBranchAddress("y_start_cm", &ys);
    tElectrons->SetBranchAddress("z_start_cm", &zs);
    tElectrons->SetBranchAddress("t_start_ns", &ts);
    tElectrons->SetBranchAddress("x_end_cm", &xe);
    tElectrons->SetBranchAddress("y_end_cm", &ye);
    tElectrons->SetBranchAddress("z_end_cm", &ze);
    tElectrons->SetBranchAddress("stop_interface", stopInterface);

    int iShotId;
    char ionStopInterface[32];
    if (tIons) {
        tIons->SetBranchAddress("shot_id", &iShotId);
        tIons->SetBranchAddress("stop_interface", ionStopInterface);
    }

    int total_shots = tSummary->GetEntries();
    std::map<int, ShotStat> stats;
    std::map<int, int> summary_nelectrons;

    for (int i = 0; i < total_shots; ++i) {
        tSummary->GetEntry(i);
        summary_nelectrons[sumShotId] = nElec;
    }

    std::cout << "正在处理数据以统计: 收集效率、增益、离子反馈率、空间偏移量..." << std::endl;

    const double mesh_tol = 1.1 * DetParams::r_wire;
    const double primary_time_tol = 1.0e-6;

    // 2. 遍历电子以获取初始位置与阳极汇总
    for (int i = 0; i < tElectrons->GetEntries(); ++i) {
        tElectrons->GetEntry(i);
        
        ShotStat& st = stats[eShotId];
        const bool is_primary = std::fabs(ts) < primary_time_tol;
        // 记录光电子的初始投放位置
        if (is_primary && !st.started) {
            st.start_x = xs;
            st.start_y = ys;
            st.started = true;
        }

        if (is_primary && !st.primary_recorded) {
            st.primary_recorded = true;
            st.primary_xe = xe;
            st.primary_ye = ye;
            st.primary_ze = ze;
            st.primary_status = eStatus;
        }

        TString face(stopInterface);
        // 原初光电子的透过/打回统计
        if (is_primary) {
            if (std::fabs(ze - DetParams::z_mesh_top) < mesh_tol) {
                st.primary_hit_mesh = 1;
            } else if (ze < (DetParams::z_mesh_top - mesh_tol)) {
                st.primary_pass_mesh = 1;
            }

            if (face == "z_max" || std::fabs(ze - DetParams::z_max) < 1.0e-3) {
                st.n_back = 1;
            }

            if (face == "z_min" || std::fabs(ze - DetParams::z_min) < 1.0e-3) {
                st.primary_to_anode = 1;
            }
        }

        // 通过Z坐标/stop_interface判断阳极收集
        if (face == "z_min" || std::fabs(ze - DetParams::z_min) < 1.0e-3) {
            st.n_anode++;
            st.sum_x += xe;
            st.sum_y += ye;
            st.sum_x2 += xe * xe;
            st.sum_y2 += ye * ye;
        }
        
        // 计算多少初始(或次级)电子被丝网边界捕获
        if (std::fabs(ze - DetParams::z_mesh_top) < mesh_tol) {
            st.n_mesh++;
        }
    }

    // 3. 遍历离子以获取反馈到光阴极 (z_max) 的数量
    if (tIons) {
        for (int i = 0; i < tIons->GetEntries(); ++i) {
            tIons->GetEntry(i);
            TString face(ionStopInterface);
            // 假设光阴极在 z_max，离子漂移到 z_max 即视为反馈离子
            if (face.Contains("z_max")) {
                stats[iShotId].n_ions_back++;
            }
        }
    }

    // 4. 计算整体指标
    int collected_shots = 0; // 成功产生雪崩并到达阳极的事例数
    int back_electrons_total = 0; // 光电子直接打回阴极的数量
    int primary_attach_before_total = 0;
    int primary_pass_mesh_total = 0;
    int primary_hit_mesh_total = 0;
    long long total_mesh_electrons = 0;
    long long total_anode_electrons = 0;
    long long total_feedback_ions = 0;

    // 用于画图的直方图
    TH1F* hGain = new TH1F("hGain", "Gain Distribution;Number of Electrons at Anode;Counts", 100, 0, 100); 
    TH1F* hShiftX = new TH1F("hShiftX", "Transverse Shift X (ExB Effect);#DeltaX (cm);Counts", 50, -0.05, 0.05);
    TH1F* hShiftY = new TH1F("hShiftY", "Transverse Shift Y (ExB Effect);#DeltaY (cm);Counts", 50, -0.05, 0.05);
    TH1F* hRMS = new TH1F("hRMS", "Avalanche Transverse RMS (Spread);RMS (cm);Counts", 50, 0, 0.02);
    TH2F* hAnodeXY = new TH2F("hAnodeXY", "Anode Electron Hit Map;X (cm);Y (cm)", 100, -0.1, 0.1, 100, -0.1, 0.1);
    TH2F* hPrimaryAttachXY = new TH2F("hPrimaryAttachXY", "Primary Attachment Map;X (cm);Y (cm)", 100, -0.1, 0.1, 100, -0.1, 0.1);

    double max_gain = 0;

    for (int s = 0; s < total_shots; ++s) {
        ShotStat& st = stats[s];
        
        back_electrons_total += st.n_back;
        primary_pass_mesh_total += st.primary_pass_mesh;
        primary_hit_mesh_total += st.primary_hit_mesh;
        total_mesh_electrons += st.n_mesh;

        const int shot_ne = summary_nelectrons.count(s) ? summary_nelectrons[s] : 0;
        const bool no_secondary = shot_ne <= 1;
        if (st.primary_recorded && st.primary_status == -7 && no_secondary) {
            primary_attach_before_total++;
            hPrimaryAttachXY->Fill(st.primary_xe, st.primary_ye);
        }
        
        if (st.n_anode > 0) {
            collected_shots++;
            total_anode_electrons += st.n_anode;
            total_feedback_ions += st.n_ions_back;

            if (st.n_anode > max_gain) max_gain = st.n_anode;

            // 中心位置 与 起始位置 的偏移 (磁场 ExB 效应)
            double mean_x = st.sum_x / st.n_anode;
            double mean_y = st.sum_y / st.n_anode;
            double dx = mean_x - st.start_x;
            double dy = mean_y - st.start_y;
            
            hShiftX->Fill(dx);
            hShiftY->Fill(dy);

            // 雪崩羽流的横向均方根扩散半径 RMS
            double var_x = (st.sum_x2 / st.n_anode) - (mean_x * mean_x);
            double var_y = (st.sum_y2 / st.n_anode) - (mean_y * mean_y);
            if (var_x < 0) var_x = 0;
            if (var_y < 0) var_y = 0;
            hRMS->Fill(std::sqrt(var_x + var_y));
        }
    }

    // 重新调整 Gain 直方图的范围，并填充
    hGain->SetBins(50, 0, max_gain * 1.1 + 1);
    for (int s = 0; s < total_shots; ++s) {
        if (stats[s].n_anode > 0) {
            hGain->Fill(stats[s].n_anode);
        }
    }

    // 填充阳极总体 Hit Map (与stop_interface分类保持一致)
    tElectrons->Draw("y_end_cm:x_end_cm>>hAnodeXY", "stop_interface==\"z_min\"", "goff");


    // 5. 输出统计算法结果
    double collection_efficiency = 100.0 * collected_shots / total_shots;
    double back_ratio = 100.0 * back_electrons_total / total_shots;
    double mesh_transparency = 0.0;
    if ((primary_pass_mesh_total + primary_hit_mesh_total) > 0) {
        // 原初电子透过率：原初光电子穿过最上层网 / (穿过最上层网 + 打在最上层网)
        mesh_transparency = 100.0 * primary_pass_mesh_total /
                            (primary_pass_mesh_total + primary_hit_mesh_total);
    }
    double primary_attach_before_ratio = (total_shots > 0) ?
        100.0 * primary_attach_before_total / total_shots : 0.0;
    double avg_gain = (collected_shots > 0) ? (double)total_anode_electrons / collected_shots : 0;
    double ibf = (total_anode_electrons > 0) ? 100.0 * total_feedback_ions / total_anode_electrons : 0.0;

    std::cout << "\n=================================================" << std::endl;
    std::cout << "               模拟整体统计结果报告                " << std::endl;
    std::cout << "=================================================" << std::endl;
    std::cout << "总尝试投点次数 (Shots) : " << total_shots << std::endl;
    std::cout << "成功测到信号次数       : " << collected_shots << " (" << collection_efficiency << " %)" << std::endl;
    std::cout << "光电子打回阴极比例     : " << back_electrons_total << " (" << back_ratio << " %)" << std::endl;
    // std::cout << "光电子成功收集效率     : " << collection_efficiency << " %" << std::endl;
    std::cout << "原初电子雪崩前吸附数   : " << primary_attach_before_total
              << " (" << primary_attach_before_ratio << " %)" << std::endl;
    std::cout << "丝网层表面截留电子数   : " << total_mesh_electrons << " (" << (double)total_mesh_electrons / total_shots * 100 << " %)" << std::endl;
    std::cout << "其余电子数（雪崩中断） : " << total_shots - collected_shots-back_electrons_total-primary_attach_before_total-total_mesh_electrons<< " (" << (double)(total_shots - collected_shots-back_electrons_total-primary_attach_before_total-total_mesh_electrons) / total_shots * 100 << " %)" << std::endl;
    std::cout << "原初电子透过率         : " << mesh_transparency << " %" << std::endl;
    std::cout << "总体平均有效增益       : " << avg_gain << " (e-/hit)" << std::endl;
    std::cout << "阳极平面收集总电子数   : " << total_anode_electrons << std::endl;
    std::cout << "阴极收集反馈离子数     : " << total_feedback_ions << std::endl;
    std::cout << "离子反馈率 (IBF)       : " << ibf << " %" << std::endl;
    std::cout << "-------------------------------------------------" << std::endl;
    std::cout << " 磁场 ExB 与扩散效应分析 (有效触发的事例): " << std::endl;
    std::cout << " 平均横向偏移 X (Mean) : " << hShiftX->GetMean() * 10000 << " um" << std::endl;
    std::cout << " 平均横向偏移 Y (Mean) : " << hShiftY->GetMean() * 10000 << " um" << std::endl;
    std::cout << " 平均空间扩散 RMS (Res): " << hRMS->GetMean() * 10000 << " um" << std::endl;
    std::cout << "=================================================\n" << std::endl;

    // 6. 绘图展示
    gStyle->SetOptStat(1111);
    gStyle->SetPalette(1);
    TCanvas* cSum = new TCanvas("cSummary", "Simulation Summary & Magnetic Field Effects", 1200, 800);
    cSum->Divide(2, 2);

    // 图1: 增益分布
    cSum->cd(1);
    gPad->SetMargin(0.12, 0.1, 0.12, 0.1);
    hGain->SetFillColor(kCyan - 9);
    hGain->Draw("HIST");

    // 图2: X,Y 偏移分布 (ExB 畸变中心)
    cSum->cd(2);
    gPad->SetMargin(0.12, 0.1, 0.12, 0.1);
    hShiftX->SetLineColor(kRed);
    hShiftX->SetLineWidth(2);
    hShiftY->SetLineColor(kBlue);
    hShiftY->SetLineWidth(2);
    hShiftX->Draw("HIST");
    hShiftY->Draw("HIST SAME");
    TLegend* leg = new TLegend(0.6, 0.75, 0.9, 0.9);
    leg->AddEntry(hShiftX, "Shift X", "l");
    leg->AddEntry(hShiftY, "Shift Y", "l");
    leg->Draw();

    // 图3: 阳极电荷 2D 击中热力图
    cSum->cd(3);
    gPad->SetMargin(0.12, 0.15, 0.12, 0.1);
    hAnodeXY->Draw("COLZ");

    // 图4: 空间扩展分布 (RMS) - 评估分辨率衰退
    cSum->cd(4);
    gPad->SetMargin(0.12, 0.1, 0.12, 0.1);
    hRMS->SetFillColor(kOrange - 9);
    hRMS->Draw("HIST");

    cSum->Update();

    // 图5: 原初电子雪崩前被吸附的位置图
    TCanvas* cAttach = new TCanvas("cPrimaryAttach", "Primary Attachment Map", 600, 500);
    gPad->SetMargin(0.12, 0.15, 0.12, 0.1);
    hPrimaryAttachXY->Draw("COLZ");
    cAttach->Update();
}
