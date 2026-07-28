/******************************
 * Author: gymcontento herry996341591@gmail.com
 * Date: 2026-05-18 11:48:00
 * LastEditors: gymcontento herry996341591@gmail.com
 * LastEditTime: 2026-06-18 00:42:31
 * FilePath: \STAPpp\src\cpp\Material.cpp
 * Description: 
 * 
 * Copyright (c) 2026 by ${git_name_email}, All Rights Reserved. 
 ******************************/
/*****************************************************************************/
/*  STAP++ : A C++ FEM code sharing the same input data file with STAP90     */
/*     Computational Dynamics Laboratory                                     */
/*     School of Aerospace Engineering, Tsinghua University                  */
/*                                                                           */
/*     Release 1.11, November 22, 2017                                       */
/*                                                                           */
/*     http://www.comdyn.cn/                                                 */
/*****************************************************************************/

#include "Material.h"
#include "Element.h"

#include <iostream>
#include <fstream>
#include <iomanip>

using namespace std;

//	Read material data from stream Input
bool CBarMaterial::Read(ifstream& Input)
{
	Input >> nset;	// Number of property set

	Input >> E >> Area;	// Young's modulus and section area

	return true;
}

//	Write material data to Stream
void CBarMaterial::Write(COutputter& output)
{
	output << setw(16) << E << setw(16) << Area << endl;
}

void CBarMaterial::ReturnMapping(const double *strain, const MaterialState &state_hist, double *sigma_trial, MaterialState &state_trial)
{
}

void CBarMaterial::GetTangentStiffness(const MaterialState &state, double *Dep)
{
}

bool CT3Material::Read(ifstream &Input)
{
	Input >> nset;	// Number of property set

	Input >> E >> poisson;	// Young's modulus and Poisson's ratio

	return true;
}

void CT3Material::Write(COutputter &output)
{
	output << setw(16) << E << setw(16) << poisson << endl;
}

void CT3Material::ReturnMapping(const double *strain, const MaterialState &state_hist, double *sigma_trial, MaterialState &state_trial)
{
}

void CT3Material::GetTangentStiffness(const MaterialState &state, double *Dep)
{
}

bool CBeamMaterial::Read(ifstream &Input)
{
	Input >> nset;	// Number of property set

	Input >> E >> nu >> Area >> Ip >> Iz >> Iy >> n1 >> n2 >> n3;	// Young's modulus, Poisson's ratio, section area, second moment of area about local z-axis and y-axis

	return true;
}

void CBeamMaterial::Write(COutputter &output)
{
	output << setw(16) << E << setw(12) << nu << setw(12) << Area << setw(12) << Ip << setw(12) << Iy << setw(12) << Iz << endl;
}

void CBeamMaterial::ReturnMapping(const double *strain, const MaterialState &state_hist, double *sigma_trial, MaterialState &state_trial)
{
}

void CBeamMaterial::GetTangentStiffness(const MaterialState &state, double *Dep)
{
}

bool CH8Material::Read(ifstream &Input)
{
	Input >> nset;	// Number of property set

	Input >> E >> nu >> sig_y0 >> H_hard;	// Young's modulus and Poisson's ratio

	return true;
}

void CH8Material::Write(COutputter &output)
{
	output << setw(16) << E << setw(12) << nu << setw(12) << sig_y0 << setw(12) << H_hard << endl;
}

void CH8Material::ReturnMapping(const double *strain, const MaterialState &state_hist, double *sigma_trial, MaterialState &state_trial)
{
	// 1. 提取材料的基本弹性参数和塑性参数
    // (由于我们在 CH8Material 内部，可以直接使用 this-> 访问类成员变量)
    double G = this->E / (2.0 * (1.0 + this->nu));       // 剪切模量
    double K = this->E / (3.0 * (1.0 - 2.0 * this->nu)); // 体变模量
    
    // 2. 提取上一载荷步收敛的历史等效塑性应变
    double alpha_n = state_hist.alpha_converged;

	// 3. 计算增量应变和弹性试探应力 (Incremental Formulation)
    // 采用增量格式: σ_trial = σ_converged + C : Δε
    // 其中 Δε = ε_current - ε_converged
    double delta_eps[6];
    for (int i = 0; i < 6; i++)
        delta_eps[i] = strain[i] - state_hist.strain_converged[i];

    double trace_deps = delta_eps[0] + delta_eps[1] + delta_eps[2]; // tr(Δε)
    double deps_vol_3 = trace_deps / 3.0;

	double sigma_trial_raw[6];
    // 正应力 = σ_converged + K*tr(Δε) + 2G*(Δε_dev)
    sigma_trial_raw[0] = state_hist.stress_converged[0] + K * trace_deps + 2.0 * G * (delta_eps[0] - deps_vol_3);
    sigma_trial_raw[1] = state_hist.stress_converged[1] + K * trace_deps + 2.0 * G * (delta_eps[1] - deps_vol_3);
    sigma_trial_raw[2] = state_hist.stress_converged[2] + K * trace_deps + 2.0 * G * (delta_eps[2] - deps_vol_3);
    // 剪应力 = τ_converged + G * Δγ
    sigma_trial_raw[3] = state_hist.stress_converged[3] + G * delta_eps[3]; // tau_xy
    sigma_trial_raw[4] = state_hist.stress_converged[4] + G * delta_eps[4]; // tau_yz
    sigma_trial_raw[5] = state_hist.stress_converged[5] + G * delta_eps[5]; // tau_zx

	// 4. 将试探应力分解为球应力 p 和偏应力 s
    double p_trial = (sigma_trial_raw[0] + sigma_trial_raw[1] + sigma_trial_raw[2]) / 3.0;
    double s_trial[6];
    s_trial[0] = sigma_trial_raw[0] - p_trial;
    s_trial[1] = sigma_trial_raw[1] - p_trial;
    s_trial[2] = sigma_trial_raw[2] - p_trial;
    s_trial[3] = sigma_trial_raw[3];
    s_trial[4] = sigma_trial_raw[4];
    s_trial[5] = sigma_trial_raw[5];

	// 5. 计算试探状态下的 Von Mises 等效应力 q_trial
    // 注意: Voigt 记法中，偏应力张量双点积 s:s 时，剪切项需要乘以 2
    double s_norm_sq = s_trial[0]*s_trial[0] + s_trial[1]*s_trial[1] + s_trial[2]*s_trial[2] +
                 2.0 * (s_trial[3]*s_trial[3] + s_trial[4]*s_trial[4] + s_trial[5]*s_trial[5]);
    double q_trial = std::sqrt(1.5 * s_norm_sq);

    // 6. 计算当前的动态屈服面半径 (考虑线性硬化 H_hard)
    double sig_y = this->sig_y0 + this->H_hard * alpha_n;

    // 7. 计算屈服函数
    double f_yield = q_trial - sig_y;

	// 8. 屈服判定与应力更新
    if (f_yield <= 1e-10) // 加一个极小的容差防止浮点误差
    {
        // ==========================================
        // 状态 A：弹性步 (未屈服或卸载)
        // ==========================================
        for (int i = 0; i < 6; i++) {
            sigma_trial[i] = sigma_trial_raw[i];
            state_trial.stress_trial[i] = sigma_trial_raw[i];
        }
        // 塑性内部变量保持不变
        state_trial.alpha_trial = alpha_n;

        // 存储试探状态量 (用于后续 GetTangentStiffness 计算一致性切线模量)
        for (int i = 0; i < 6; i++) state_trial.s_trial_dev[i] = s_trial[i];
        state_trial.q_trial = q_trial;
        state_trial.delta_gamma = 0.0;
    }
	else
    {
        // ==========================================
        // 状态 B：塑性步 (屈服，执行径向回映修正)
        // ==========================================
        // a. 计算塑性乘子增量 (delta_gamma)
        double delta_gamma = f_yield / (3.0 * G + this->H_hard);

        // b. 计算径向拉回缩放因子 (Radial Return Factor)
        double return_factor = 1.0 - (3.0 * G * delta_gamma) / q_trial;

        // c. 更新真实应力：将偏应力按比例拉回，再加上不受塑性影响的球应力 p
        sigma_trial[0] = return_factor * s_trial[0] + p_trial;
        sigma_trial[1] = return_factor * s_trial[1] + p_trial;
        sigma_trial[2] = return_factor * s_trial[2] + p_trial;
        sigma_trial[3] = return_factor * s_trial[3];
        sigma_trial[4] = return_factor * s_trial[4];
        sigma_trial[5] = return_factor * s_trial[5];

        // d. 将更新后的真实应力写入临时状态内存
        for (int i = 0; i < 6; i++) {
            state_trial.stress_trial[i] = sigma_trial[i];
        }
        
        // e. 累加等效塑性应变
        state_trial.alpha_trial = alpha_n + delta_gamma;

        // 存储试探状态量 (用于后续 GetTangentStiffness 计算一致性切线模量)
        for (int i = 0; i < 6; i++) state_trial.s_trial_dev[i] = s_trial[i];
        state_trial.q_trial = q_trial;
        state_trial.delta_gamma = delta_gamma;
    }

}

void CH8Material::GetTangentStiffness(const MaterialState &state, double *Dep)
{
    // 清零 Dep 数组 (6×6 = 36)
    for (int i = 0; i < 36; i++) Dep[i] = 0.0;

    double G = this->E / (2.0 * (1.0 + this->nu));       // 剪切模量
    double K = this->E / (3.0 * (1.0 - 2.0 * this->nu)); // 体变模量
    double H = this->H_hard;                              // 硬化模量

    double delta_gamma = state.delta_gamma;

    // ================================================================
    // 情况 1：弹性步 (delta_gamma ≈ 0)，直接返回弹性刚度矩阵 D_e
    // ================================================================
    if (delta_gamma < 1.0e-14)
    {
        // D_e = 3K·K_vol + 2G·I_dev
        // 3K·K_vol: K for all normal-normal entries
        // 2G·I_dev: for normal: 4G/3 on diag, -2G/3 off diag; for shear: G on diag
        double D11 = K + 4.0 * G / 3.0;   // = λ + 2G
        double D12 = K - 2.0 * G / 3.0;   // = λ
        double D44 = G;

        Dep[0*6+0] = D11; Dep[0*6+1] = D12; Dep[0*6+2] = D12;
        Dep[1*6+0] = D12; Dep[1*6+1] = D11; Dep[1*6+2] = D12;
        Dep[2*6+0] = D12; Dep[2*6+1] = D12; Dep[2*6+2] = D11;
        Dep[3*6+3] = D44; Dep[4*6+4] = D44; Dep[5*6+5] = D44;
        return;
    }

    // ================================================================
    // 情况 2：塑性步，计算切线模量
    // ================================================================
    // 计算单位偏应力方向 n = s_trial / ||s_trial|| (tensorial norm)
    double q_trial = state.q_trial;
    double s_norm_sq = 0.0;
    double n[6];
    for (int i = 0; i < 6; i++) {
        s_norm_sq += state.s_trial_dev[i] * state.s_trial_dev[i];
    }
    // 剪切分量在张量范数中需乘以 2 (Voigt 约定)
    for (int i = 3; i < 6; i++) {
        s_norm_sq += state.s_trial_dev[i] * state.s_trial_dev[i];
    }
    double s_norm = std::sqrt(s_norm_sq);

    // 防止除以零 (零应力状态不应进入塑性步, 但为安全做保护)
    if (s_norm < 1.0e-14)
    {
        // 退化到弹性
        double D11 = K + 4.0 * G / 3.0;
        double D12 = K - 2.0 * G / 3.0;
        double D44 = G;
        Dep[0*6+0] = D11; Dep[0*6+1] = D12; Dep[0*6+2] = D12;
        Dep[1*6+0] = D12; Dep[1*6+1] = D11; Dep[1*6+2] = D12;
        Dep[2*6+0] = D12; Dep[2*6+1] = D12; Dep[2*6+2] = D11;
        Dep[3*6+3] = D44; Dep[4*6+4] = D44; Dep[5*6+5] = D44;
        return;
    }

    for (int i = 0; i < 6; i++) {
        n[i] = state.s_trial_dev[i] / s_norm;
    }

#ifdef USE_CONTINUUM_TANGENT
    // ================================================================
    // 连续切线模量 (Continuum Tangent)
    // 公式: Dep = 3K·K_vol + 2G·I_dev + (-6G²/(3G+H)) · n⊗n
    // 注: 不含径向回映因子 θ，相当于 θ=1 的特例
    // ================================================================
    double coeff_nn = -6.0 * G * G / (3.0 * G + H);

    // --- 正应力-正应力子块 (3×3) ---
    for (int i = 0; i < 3; i++) {
        for (int j = i; j < 3; j++) {
            double elastic_part = K + 2.0 * G * ((i == j) ? 2.0/3.0 : -1.0/3.0);
            Dep[i*6+j] = elastic_part + coeff_nn * n[i] * n[j];
            if (i != j) Dep[j*6+i] = Dep[i*6+j];
        }
    }

    // --- 剪应力-剪应力子块 (3×3) ---
    for (int i = 3; i < 6; i++) {
        for (int j = i; j < 6; j++) {
            double elastic_part = (i == j) ? G : 0.0;
            Dep[i*6+j] = elastic_part + coeff_nn * n[i] * n[j];
            if (i != j) Dep[j*6+i] = Dep[i*6+j];
        }
    }

    // --- 正应力-剪应力耦合子块 ---
    for (int i = 0; i < 3; i++) {
        for (int j = 3; j < 6; j++) {
            Dep[i*6+j] = coeff_nn * n[i] * n[j];
            Dep[j*6+i] = Dep[i*6+j];
        }
    }
#else
    // ================================================================
    // 一致性切线模量 (Consistent / Algorithmic Tangent)
    // 公式: Dep = 3K·K_vol + 2G·θ·I_dev + [2G·(1-θ) - 6G²/(3G+H)]·n⊗n
    // 参考: Simo & Taylor (1985), Crisfield / de Souza Neto
    // ================================================================

    // 计算径向回映因子 theta = 1 - 3G·Δγ/q_trial
    double theta = 1.0 - (3.0 * G * delta_gamma) / q_trial;
    double coeff_nn = 2.0 * G * (1.0 - theta) - 6.0 * G * G / (3.0 * G + H);
    double twoG_theta = 2.0 * G * theta;

    // --- 正应力-正应力子块 (3×3) ---
    for (int i = 0; i < 3; i++) {
        for (int j = i; j < 3; j++) {
            double elastic_part = K + twoG_theta * ((i == j) ? 2.0/3.0 : -1.0/3.0);
            Dep[i*6+j] = elastic_part + coeff_nn * n[i] * n[j];
            if (i != j) Dep[j*6+i] = Dep[i*6+j];
        }
    }

    // --- 剪应力-剪应力子块 (3×3) ---
    for (int i = 3; i < 6; i++) {
        for (int j = i; j < 6; j++) {
            double elastic_part = (i == j) ? G * theta : 0.0;
            Dep[i*6+j] = elastic_part + coeff_nn * n[i] * n[j];
            if (i != j) Dep[j*6+i] = Dep[i*6+j];
        }
    }

    // --- 正应力-剪应力耦合子块 ---
    for (int i = 0; i < 3; i++) {
        for (int j = 3; j < 6; j++) {
            Dep[i*6+j] = coeff_nn * n[i] * n[j];
            Dep[j*6+i] = Dep[i*6+j];
        }
    }
#endif
}

bool CShellMaterial::Read(ifstream &Input)
{
    Input >> nset;	// Number of property set

	Input >> E >> nu >> h;	// Young's modulus and Poisson's ratio

	return true;
}

void CShellMaterial::Write(COutputter &output)
{
	output << setw(16) << E << setw(12) << nu << setw(12) << h << endl;
}

void CShellMaterial::ReturnMapping(const double *strain, const MaterialState &state_hist, double *sigma_trial, MaterialState &state_trial)
{
}

void CShellMaterial::GetTangentStiffness(const MaterialState &state, double *Dep)
{
}

bool CPlateMaterial::Read(ifstream &Input)
{
    Input >> nset;	// Number of property set

	Input >> E >> nu >> h;	// Young's modulus and Poisson's ratio

	return true;
}

void CPlateMaterial::Write(COutputter &output)
{
	output << setw(16) << E << setw(12) << nu << setw(12) << h << endl;
}

void CPlateMaterial::ReturnMapping(const double *strain, const MaterialState &state_hist, double *sigma_trial, MaterialState &state_trial)
{
}

void CPlateMaterial::GetTangentStiffness(const MaterialState &state, double *Dep)
{
}
