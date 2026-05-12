#include <iostream>
#include <cmath>
#include <cstdio>
#include <string>
#include "Garfield/MediumMagboltz.hh"
#include "Garfield/ComponentComsol.hh"
#include "Garfield/Sensor.hh"
#include "Garfield/AvalancheMicroscopic.hh"
#include "Garfield/AvalancheMC.hh"
#include "Garfield/ViewField.hh"
#include "Garfield/ViewDrift.hh"
#include "Garfield/FundamentalConstants.hh"
#include "TCanvas.h"
#include "TFile.h"
#include "TROOT.h"
#include "TTree.h"
#include "TVector3.h"
using namespace Garfield;

int main(int argc, char *argv[])
{
    // =========================================================
    // 1. 设置气体混合物 (以 Ar/CO2 93/7 为例)
    // =========================================================
    MediumMagboltz gas;
    gas.SetComposition("ne", 90., "cf4", 10.); 
    gas.SetTemperature(293.15); // 室温 (K)
    gas.SetPressure(760.);      // 标准大气压 (Torr)
    // 初始化并加载 Magboltz 的电子截面数据 (第一次运行可能需要一些时间)
    gas.Initialise(true);

    // 加载氩离子在氩气中的迁移率数据文件
    // 本地（build目录或工作目录）必须存在 IonMobility文件
    gas.LoadIonMobility("IonMobility_Ne+_Ne.txt");

    // 如果模拟氩气，通常需要考虑 Penning 效应以获得准确的增益
    gas.EnablePenningTransfer(0.4, 0.0, "ne");

    // =========================================================
    // 2. 导入 COMSOL 场图
    // =========================================================
    ComponentComsol cmp;
    // 依次传入：网格文件, 介电常数文件, 电场数据文件
    cmp.Initialise("../TMM_0.mphtxt", "../TMM_0_dielectrics.dat", "../TMM_0_field.txt");

    // 验证导入的坐标范围。
    // 注意：Garfield++ 内部使用 厘米(cm)！
    // COMSOL 6.0 的 mphtxt 表头通常包含长度单位并会自动缩放，
    // 如果这里打印的边界数值不对，你需要手动缩放网格或在 COMSOL 建模时就设为 cm。
    cmp.EnablePeriodicityX();
    cmp.EnablePeriodicityY();
    cmp.PrintRange();

    double xmin = 0., ymin = 0., zmin = 0.;
    double xmax = 0.005, ymax = 0.005, zmax = 0.636;
    // cmp.GetBoundingBox(xmin, ymin, zmin, xmax, ymax, zmax);

    // 将气体介质与 COMSOL 中的气体域(域索引可能从 0 开始) 关联起来
    cmp.SetMedium(0, &gas);


    // =========================================================
    // 3. 设置传感器与磁场
    // =========================================================
    Sensor sensor;
    sensor.AddComponent(&cmp);
    // 传感器范围稍大于你的几何体尺寸即可
    sensor.SetArea(-5, -5, -1, 5, 5, 2);
    
    // =========================================================
    // 磁场配置 (易于修改)
    // =========================================================
    // 磁场大小 (Tesla)，默认 0.1 T
    double B_magnitude = 0.1;
    // 磁场方向，默认垂直于电场(z轴)，指向x方向
    TVector3 B_dir(1.0, 0.0, 0.0);
    B_dir = B_dir.Unit() * B_magnitude;
    cmp.SetMagneticField(B_dir.X(), B_dir.Y(), B_dir.Z());

    // =========================================================
    // 4. 设置微观雪崩追踪 (AvalancheMicroscopic) 和宏观离子追踪 (AvalancheMC)
    // =========================================================
    AvalancheMicroscopic aval;
    aval.SetSensor(&sensor);
    
    AvalancheMC driftIon;
    driftIon.SetSensor(&sensor);
    driftIon.SetDistanceSteps(2.e-4); // 离子漂移步长 (cm)，保证精度

    // =========================================================
    // 5. 可视化设置 (可选)
    // =========================================================
    gROOT->SetBatch(true);
    ViewDrift driftView;
    aval.EnablePlotting(&driftView); // 开启轨迹绘制
    TCanvas *c1 = new TCanvas("c1", "Avalanche Simulation", 800, 600);
    driftView.SetCanvas(c1);

    // =========================================================
    // 终止界面分类函数
    // =========================================================
    auto classifyStopInterface = [&](const double x, const double y,
                                     const double z) -> std::string {
        constexpr double tol = 1.e-5;
        if (std::fabs(z - zmin) < tol) return "z_min";
        if (std::fabs(z - zmax) < tol) return "z_max";
        if (std::fabs(x - xmin) < tol) return "x_min_periodic";
        if (std::fabs(x - xmax) < tol) return "x_max_periodic";
        if (std::fabs(y - ymin) < tol) return "y_min_periodic";
        if (std::fabs(y - ymax) < tol) return "y_max_periodic";
        return "inside_volume";
    };

    // =========================================================
    // ROOT 输出设置
    // =========================================================
    TFile outFile("avalanche_output.root", "RECREATE");
    TTree endpointTree("electron_endpoints", "Electron endpoint summary");

    int trackId = 0;
    int shotId = 0;
    int status = 0;
    double xs = 0., ys = 0., zs = 0., ts = 0., es = 0.;
    double xe = 0., ye = 0., ze = 0., te = 0., ee = 0.;
    char stopInterface[32] = {0};

    endpointTree.Branch("shot_id", &shotId, "shot_id/I");
    endpointTree.Branch("track_id", &trackId, "track_id/I");
    endpointTree.Branch("status", &status, "status/I");
    endpointTree.Branch("x_start_cm", &xs, "x_start_cm/D");
    endpointTree.Branch("y_start_cm", &ys, "y_start_cm/D");
    endpointTree.Branch("z_start_cm", &zs, "z_start_cm/D");
    endpointTree.Branch("t_start_ns", &ts, "t_start_ns/D");
    endpointTree.Branch("e_start_eV", &es, "e_start_eV/D");
    endpointTree.Branch("x_end_cm", &xe, "x_end_cm/D");
    endpointTree.Branch("y_end_cm", &ye, "y_end_cm/D");
    endpointTree.Branch("z_end_cm", &ze, "z_end_cm/D");
    endpointTree.Branch("t_end_ns", &te, "t_end_ns/D");
    endpointTree.Branch("e_end_eV", &ee, "e_end_eV/D");
    endpointTree.Branch("stop_interface", stopInterface, "stop_interface/C");

    TTree ionTree("ion_endpoints", "Ion endpoint summary");
    int ionTrackId = 0;
    int ionStatus = 0;
    double ixs = 0., iys = 0., izs = 0., its = 0.;
    double ixe = 0., iye = 0., ize = 0., ite = 0.;
    char ionStopInterface[32] = {0};

    ionTree.Branch("shot_id", &shotId, "shot_id/I");
    ionTree.Branch("track_id", &ionTrackId, "track_id/I");
    ionTree.Branch("status", &ionStatus, "status/I");
    ionTree.Branch("x_start_cm", &ixs, "x_start_cm/D");
    ionTree.Branch("y_start_cm", &iys, "y_start_cm/D");
    ionTree.Branch("z_start_cm", &izs, "z_start_cm/D");
    ionTree.Branch("t_start_ns", &its, "t_start_ns/D");
    ionTree.Branch("x_end_cm", &ixe, "x_end_cm/D");
    ionTree.Branch("y_end_cm", &iye, "y_end_cm/D");
    ionTree.Branch("z_end_cm", &ize, "z_end_cm/D");
    ionTree.Branch("t_end_ns", &ite, "t_end_ns/D");
    ionTree.Branch("stop_interface", ionStopInterface, "stop_interface/C");

    TTree summaryTree("shot_summary", "Shot summary");
    int sumShotId = 0, sumNe = 0, sumNi = 0, sumNeAnode = 0;
    summaryTree.Branch("shot_id", &sumShotId, "shot_id/I");
    summaryTree.Branch("n_electrons", &sumNe, "n_electrons/I");
    summaryTree.Branch("n_ions", &sumNi, "n_ions/I");
    summaryTree.Branch("n_electrons_anode", &sumNeAnode, "n_electrons_anode/I");

    // =========================================================
    // 6. 多次投点模拟
    // =========================================================
    int numShots = 10;  // 投放电子的次数，可随意改
    double z0 = 0.5;    // 假设 0.5 cm 是漂移区
    double t0 = 0.0;    // 初始时间 ns
    double e0 = 0.1;    // 初始动能 eV
    
    // xy平面内网格宽度
    double dx_cell = (xmax - xmin) / 2.0;
    double dy_cell = (ymax - ymin) / 2.0;
    
    std::cout << "Starting " << numShots << " avalanche simulations with B-field..." << std::endl;
    
    for (int shot = 0; shot < numShots; ++shot) {
        // 在xy平面内均匀分布投点
        // 可以改成随机分布或其他分布方式
        double frac_x = (shot % 3) / 3.0;  // 在 [0, 1) 范围内
        double frac_y = (shot / 3) / (numShots / 3.0);  // 在 [0, 1) 范围内
        double x0 = xmin + (xmax - xmin) * (0.3 + 0.4 * frac_x);  // 避开边界
        double y0 = ymin + (ymax - ymin) * (0.3 + 0.4 * frac_y);  // 避开边界
        double dz = -1.;  // 初始方向沿负z
        
        std::cout << "  Shot " << shot + 1 << "/" << numShots << ": (" 
                  << x0 << ", " << y0 << ", " << z0 << ")" << std::endl;
        
        // 运行模拟
        aval.AvalancheElectron(x0, y0, z0, t0, e0, 0., 0., dz);
        
        // 获取此次雪崩的统计
        int ne = 0, ni = 0;
        aval.GetAvalancheSize(ne, ni);
        std::cout << "    -> Generated: " << ne << " electrons, " << ni << " ions" << std::endl;
        
        sumShotId = shot;
        sumNe = ne;
        sumNi = ni;
        sumNeAnode = 0;
        
        // 记录此shot的所有电子端点，并对新产生的离子进行追踪
        const int nEndpoints = aval.GetNumberOfElectronEndpoints();
        for (int i = 0; i < nEndpoints; ++i) {
            aval.GetElectronEndpoint(i, xs, ys, zs, ts, es, xe, ye, ze, te, ee,
                                     status);
            shotId = shot;
            trackId = trackId + 1;
            const std::string face = classifyStopInterface(xe, ye, ze);
            std::snprintf(stopInterface, sizeof(stopInterface), "%s", face.c_str());
            endpointTree.Fill();
            
            // 假设阳极处于 z_min 面 (由于电场朝向通常导致电子向 z_min 运动，具体由电场分布决定)
            if (face == "z_min" || status == -5) {
                sumNeAnode++;
            }
            
            // 电子轨迹的起点是离子诞生的起点 (跳过人工投入的第0号源电子，实际中常常所有 i>0 的就是气体电离产生的次级电子)
            if (i > 0) {
                driftIon.DriftIon(xs, ys, zs, ts);
                const int nIons = driftIon.GetNumberOfIonEndpoints();
                for (int j = 0; j < nIons; ++j) {
                    driftIon.GetIonEndpoint(j, ixs, iys, izs, its, ixe, iye, ize, ite, ionStatus);
                    ionTrackId = i;
                    const std::string iface = classifyStopInterface(ixe, iye, ize);
                    std::snprintf(ionStopInterface, sizeof(ionStopInterface), "%s", iface.c_str());
                    ionTree.Fill();
                }
            }
        }
        
        summaryTree.Fill();
    }

    driftView.Plot();
    c1->SaveAs("drift_tracks.png");

    endpointTree.Write();
    ionTree.Write();
    summaryTree.Write();
    outFile.Close();
    std::cout << "Saved endpoint data to avalanche_output.root" << std::endl;
    std::cout << "Saved drift plot to drift_tracks.png" << std::endl;

    delete c1;

    return 0;
}