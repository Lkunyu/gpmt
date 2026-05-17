#ifndef DETECTOR_PARAMS_H
#define DETECTOR_PARAMS_H

namespace DetParams {
    // 横向周期尺寸 (螺距) 与 丝半径 (单位: cm)
    const double pitch = 0.005;      
    const double r_wire = 0.0010;    

    // 各层气隙厚度 (单位: cm)
    const double gap_drift = 0.200; 
    const double gap_PA = 0.05;     
    const double gap_SA = 0.05;     
    const double gap_TA = 0.03;     

    // Z轴边界坐标 (单位: cm)
    const double z_min = 0.0;        // 阳极底部
    const double z_max = gap_drift + gap_PA + gap_SA + gap_TA+6*r_wire; // 顶部光阴极 (0.336)
    
    // 最上层丝网的位置 (假设在光阴极下方 drift 区的距离处)
    const double z_mesh_top = z_max - gap_drift-r_wire;
}

#endif // DETECTOR_PARAMS_H
