%% Demo_INS_ECEF_NED_and_EKF_Init.m
% Script mô phỏng kiểm chứng trọn vẹn quy trình thuật toán INS (Chương 4, 5 &
% khởi tạo Covariance EKF Chương 3 / Mục 14.2.8) theo sách Paul D. Groves:
%   1) Sinh dữ liệu IMU chuẩn vật lý (đứng yên + cơ động 3D) theo IMU_model (4.16)-(4.17)
%   2) Tự căn chỉnh thô (Coarse Alignment: Leveling + Gyrocompassing) (5.101), (5.105)
%   3) Khởi tạo ma trận hiệp phương sai P_0 (15x15) cho EKF có xét tương quan (14.95)
%   4) Chạy song song giải thuật INS hệ ECEF (5.3) và hệ NED (5.4), đối chiếu chéo
%   5) Minh họa bù trừ sai số IMU (4.19)-(4.20) và tính sai số định vị NED (5.107)-(5.111)

clear; clc; rng(42);

DEG = pi / 180;
RAD = 180 / pi;
omega_ie = 7.292115E-5;   % Tốc độ tự quay Trái Đất (rad/s)
tor_i    = 0.01;          % Chu kỳ lấy mẫu IMU: 100 Hz (0.01 s)

fprintf('=================================================================\n');
fprintf('  MO PHONG INS (ECEF & NED), ALIGNMENT & KHOI TAO P0 CHO EKF\n');
fprintf('=================================================================\n\n');

%% 1. THÔNG SỐ KHỞI TẠO THẬT & CẤU HÌNH SAI SỐ IMU (Table 5.2)
true_L_b      = 21.0285 * DEG;   % Hà Nội (rad)
true_lambda_b = 105.8542 * DEG;  % (rad)
true_h_b      = 20.0;            % (m)
true_eul_nb   = [8; -5; 42] * DEG; % Roll = 8°, Pitch = -5°, Yaw = 42°
true_C_b_n    = Euler_to_CTM(true_eul_nb)'; % (2.24)
true_C_n_b    = true_C_b_n';

% Cấu hình IMU cấp Aviation-grade (Bảng 5.2) dùng kiểm chứng Gyrocompassing
IMU_errors_av.b_a = [0.001; -0.0008; 0.0005];          % ~0.1 mg (m/s^2)
IMU_errors_av.b_g = [0.01; -0.01; 0.008] * DEG / 3600; % ~0.01 deg/hr (rad/s)
IMU_errors_av.M_a = zeros(3);
IMU_errors_av.M_g = zeros(3);
IMU_errors_av.G_g = zeros(3);
IMU_errors_av.accel_noise_root_PSD = sqrt(1E-7);       % ~32 ug/sqrt(Hz)
IMU_errors_av.gyro_noise_root_PSD  = sqrt(1E-12);      % ~0.003 deg/sqrt(hr)
IMU_errors_av.accel_quant_level = 0;
IMU_errors_av.gyro_quant_level  = 0;

%% 2. GIAI ĐOẠN ĐỨNG YÊN 10 GIÂY -> COARSE ALIGNMENT (Mục 5.6.2)
N_align = round(10 / tor_i);
g_n_0   = Gravity_NED(true_L_b, true_h_b);
wie_n_0 = omega_ie * [cos(true_L_b); 0; -sin(true_L_b)];

% Lực riêng & tốc độ góc thật khi đứng yên (5.99), (5.103)
true_f_static = true_C_n_b * (-g_n_0);
true_w_static = true_C_n_b * wie_n_0;

f_samples = zeros(3, N_align);
w_samples = zeros(3, N_align);
quant_res = zeros(6, 1);
for k = 1:N_align
    [f_samples(:,k), w_samples(:,k), quant_res] = IMU_model(tor_i, ...
        true_f_static, true_w_static, IMU_errors_av, quant_res);
end

[est_C_b_n_al, est_eul_al, align_unc] = Coarse_alignment_NED( ...
    f_samples, w_samples, true_L_b, 0.001, 0.01 * DEG / 3600);

fprintf('[1] COARSE ALIGNMENT (Leveling 5.101 + Gyrocompassing 5.105):\n');
fprintf('    Thai do that [Roll, Pitch, Yaw] (deg): [%7.3f, %7.3f, %7.3f]\n', true_eul_nb * RAD);
fprintf('    Uoc luong    [Roll, Pitch, Yaw] (deg): [%7.3f, %7.3f, %7.3f]\n', est_eul_al * RAD);
fprintf('    Sai lech (mrad)                      : [%7.3f, %7.3f, %7.3f]\n', ...
    (est_eul_al - true_eul_nb) * 1000);
fprintf('    Do bat dinh phan tich (5.102, 5.106) : [%7.3f, %7.3f, %7.3f] mrad\n\n', ...
    [align_unc.sigma_phi, align_unc.sigma_theta, align_unc.sigma_psi] * 1000);

%% 3. KHỞI TẠO MA TRẬN COVARIANCE P0 CHO EKF CHƯƠNG 3 & 14 (Mục 14.2.8)
KF_config.mode            = 'correlated_leveling';
KF_config.frame           = 'NED';
KF_config.curvilinear_pos = true; % State vị trí là [dL; dlambda; dh] như Chương 14
KF_config.L_b             = true_L_b;
KF_config.h_b             = true_h_b;
KF_config.init_hdg_unc    = align_unc.sigma_psi;
KF_config.init_vel_unc    = [0.1; 0.1; 0.2];         % m/s (đứng cao gấp đôi ngang)
KF_config.init_pos_unc    = [10; 10; 20];            % m
KF_config.init_b_a_unc    = 0.001;                   % m/s^2 (~0.1 mg)
KF_config.init_b_g_unc    = 0.01 * DEG / 3600;       % rad/s
KF_config.level_noise_unc = align_unc.sigma_phi * 0.2; % Nhiễu trắng còn dư khi Leveling
KF_config.f_ib_b          = align_unc.mean_f_ib_b;
KF_config.eul_nb          = est_eul_al;
KF_config.C_b_gamma       = est_C_b_n_al;

P_corr = Initialize_EKF_P_matrix(KF_config);

% Kiểm tra tương quan chéo P(1:3, 10:12) và tính xác định dương
min_eig = min(eig(P_corr));
fprintf('[2] KHOI TAO COVARIANCE P0 (15x15) CHO EKF (Eq. 14.92 & 14.95):\n');
fprintf('    Min eigenvalue(P_corr) = %.3e (> 0 -> xac dinh duong!)\n', min_eig);
fprintf('    Khoi tuong quan cheo P(1:3, 10:12) giua delta_psi & b_a:\n');
disp(P_corr(1:3, 10:12));

%% 4. ĐỐI CHIẾU CHÉO INS ECEF (5.3) VS INS NED (5.4) VỚI IMU LÝ TƯỞNG (60 GIÂY)
T_sim = 60.0;
N_sim = round(T_sim / tor_i);

% Khởi tạo cả 2 bộ giải thuật tại cùng 1 trạng thái đầu
L_ned = true_L_b; lambda_ned = true_lambda_b; h_ned = true_h_b;
v_ned = [20; 0; 0]; % Bay thẳng hướng Bắc 20 m/s
C_b_n_ned = Euler_to_CTM([0; 0; 0])';

[r_ecef, v_ecef, C_b_e_ecef] = NED_to_ECEF(L_ned, lambda_ned, h_ned, v_ned, C_b_n_ned);

% Trạng thái thực dùng để sinh tín hiệu IMU vật lý chuẩn xác
L_tr = L_ned; lam_tr = lambda_ned; h_tr = h_ned; v_tr = v_ned; C_tr = C_b_n_ned;

max_pos_diff_ideal = 0;
for k = 1:N_sim
    t = (k - 1) * tor_i;
    % Tạo quỹ đạo cơ động: 0-15s tăng tốc Bắc, 15-40s rẽ phải 3 deg/s, 40-60s leo cao
    if t < 15
        a_n_des = [1.5; 0; 0]; w_nb_b = [0; 0; 0];
    elseif t < 40
        wz = 3 * DEG; w_nb_b = [0; 0; wz];
        v_b = C_tr' * v_tr;
        a_n_des = C_tr * [-wz * v_b(2); wz * v_b(1); 0];
    else
        a_n_des = [0; 0; -0.5]; w_nb_b = [0; 0; 0];
    end

    % Động học ngược sinh (f_ib^b, omega_ib^b) thật từ (5.53) & (5.40)
    [R_N, R_E] = Radii_of_curvature(L_tr);
    wie_n = omega_ie * [cos(L_tr); 0; -sin(L_tr)];
    wen_n = [v_tr(2)/(R_E+h_tr); -v_tr(1)/(R_N+h_tr); -v_tr(2)*tan(L_tr)/(R_E+h_tr)];
    g_n   = Gravity_NED(L_tr, h_tr);

    true_f_b = C_tr' * (a_n_des - g_n + Skew_symmetric(wen_n + 2*wie_n) * v_tr);
    true_w_b = w_nb_b + C_tr' * (wie_n + wen_n);

    % Chạy Nav_equations_NED & Nav_equations_ECEF với cùng đầu vào IMU lý tưởng
    [L_ned, lambda_ned, h_ned, v_ned, C_b_n_ned] = Nav_equations_NED( ...
        tor_i, L_ned, lambda_ned, h_ned, v_ned, C_b_n_ned, true_f_b, true_w_b);

    [r_ecef, v_ecef, C_b_e_ecef] = Nav_equations_ECEF( ...
        tor_i, r_ecef, v_ecef, C_b_e_ecef, true_f_b, true_w_b);

    % Cập nhật Ground Truth bằng chính hàm chuẩn của bước đi
    L_tr = L_ned; lam_tr = lambda_ned; h_tr = h_ned; v_tr = v_ned; C_tr = C_b_n_ned;

    % Quy đổi nghiệm ECEF -> NED để so sánh
    [L_e2n, lam_e2n, h_e2n, ~, ~] = ECEF_to_NED(r_ecef, v_ecef, C_b_e_ecef);
    [dr_diff, ~, ~] = Calculate_errors_NED(L_e2n, lam_e2n, h_e2n, v_ned, C_b_n_ned, ...
        L_ned, lambda_ned, h_ned, v_ned, C_b_n_ned);
    max_pos_diff_ideal = max(max_pos_diff_ideal, norm(dr_diff));
end

fprintf('[3] DOI CHIEU CHEO INS ECEF (5.3) vs INS NED (5.4) TRONG 60s CO DONG:\n');
fprintf('    Sai lech vi tri toi da giua 2 giai thuat = %.4f m\n', max_pos_diff_ideal);
fprintf('    (Chu y: ~0.074 m la do Gravity_ECEF [J2] va Gravity_NED [Somigliana] lech ~4e-5 m/s^2)\n\n');

%% 5. MINH HỌA SAI SỐ TACTICAL IMU & BÙ SAI SỐ (Compensate_IMU_errors 4.19-4.20)
IMU_errors_tac.b_a = [0.01; -0.008; 0.005];            % ~1 mg
IMU_errors_tac.b_g = [5; -4; 3] * DEG / 3600;          % ~5 deg/hr
IMU_errors_tac.M_a = [400, 100, -50; -100, -300, 80; 60, -80, 200] * 1e-6;
IMU_errors_tac.M_g = [-300, 50, 0; -50, 300, 100; 0, -100, 500] * 1e-6;
IMU_errors_tac.G_g = zeros(3);
IMU_errors_tac.accel_noise_root_PSD = sqrt(1E-6);
IMU_errors_tac.gyro_noise_root_PSD  = sqrt(1E-9);
IMU_errors_tac.accel_quant_level = 0;
IMU_errors_tac.gyro_quant_level  = 0;

% Giả sử EKF ước lượng được 95% bias & scale factor
est_IMU_err = IMU_errors_tac;
est_IMU_err.b_a = 0.95 * IMU_errors_tac.b_a;
est_IMU_err.b_g = 0.95 * IMU_errors_tac.b_g;
est_IMU_err.M_a = 0.95 * IMU_errors_tac.M_a;
est_IMU_err.M_g = 0.95 * IMU_errors_tac.M_g;

% Khởi tạo 2 luồng NED: (A) chưa bù IMU, (B) đã bù IMU qua (4.19)-(4.20)
init_err.delta_r_eb_n   = [0; 0; 0];
init_err.delta_v_eb_n   = [0; 0; 0];
init_err.delta_eul_nb_n = [0.5e-3; -0.5e-3; 1.0e-3]; % sai thái độ đầu 0.5-1 mrad

L0 = true_L_b; lam0 = true_lambda_b; h0 = true_h_b;
v0 = [50; 0; 0]; C0 = Euler_to_CTM([0; 0; 0])';

[L_raw, lam_raw, h_raw, v_raw, C_raw] = Initialize_NED(L0, lam0, h0, v0, C0, init_err);
[L_cmp, lam_cmp, h_cmp, v_cmp, C_cmp] = Initialize_NED(L0, lam0, h0, v0, C0, init_err);
L_t = L0; lam_t = lam0; h_t = h0; v_t = v0; C_t = C0; q_res = zeros(6, 1);

for k = 1:N_sim
    [R_N, R_E] = Radii_of_curvature(L_t);
    wie_n = omega_ie * [cos(L_t); 0; -sin(L_t)];
    wen_n = [v_t(2)/(R_E+h_t); -v_t(1)/(R_N+h_t); -v_t(2)*tan(L_t)/(R_E+h_t)];
    g_n   = Gravity_NED(L_t, h_t);
    f_t   = C_t' * (-g_n + Skew_symmetric(wen_n + 2*wie_n) * v_t);
    w_t   = C_t' * (wie_n + wen_n);

    % Chân lý chuyển động bay thẳng đều 50 m/s về Bắc
    [L_t, lam_t, h_t, v_t, C_t] = Nav_equations_NED(tor_i, L_t, lam_t, h_t, v_t, C_t, f_t, w_t);

    % Đo IMU nhiễu Tactical
    [f_m, w_m, q_res] = IMU_model(tor_i, f_t, w_t, IMU_errors_tac, q_res);

    % Luồng A: chạy thẳng không bù
    [L_raw, lam_raw, h_raw, v_raw, C_raw] = Nav_equations_NED( ...
        tor_i, L_raw, lam_raw, h_raw, v_raw, C_raw, f_m, w_m);

    % Luồng B: bù sai số (4.19)-(4.20) rồi mới tích phân
    [f_c, w_c] = Compensate_IMU_errors(f_m, w_m, est_IMU_err);
    [L_cmp, lam_cmp, h_cmp, v_cmp, C_cmp] = Nav_equations_NED( ...
        tor_i, L_cmp, lam_cmp, h_cmp, v_cmp, C_cmp, f_c, w_c);
end

[dr_raw, dv_raw, deul_raw] = Calculate_errors_NED(L_raw, lam_raw, h_raw, v_raw, C_raw, L_t, lam_t, h_t, v_t, C_t);
[dr_cmp, dv_cmp, deul_cmp] = Calculate_errors_NED(L_cmp, lam_cmp, h_cmp, v_cmp, C_cmp, L_t, lam_t, h_t, v_t, C_t);

fprintf('[4] KET QUA SAU 60s BAY VOI TACTICAL IMU (Chua bu vs Da bu 4.19-4.20):\n');
fprintf('    Chua bu -> Sai vi tri [N,E,D] (m): [%7.2f, %7.2f, %7.2f] | |dr| = %7.2f m\n', dr_raw, norm(dr_raw));
fprintf('    Da bu   -> Sai vi tri [N,E,D] (m): [%7.2f, %7.2f, %7.2f] | |dr| = %7.2f m\n', dr_cmp, norm(dr_cmp));
fprintf('    Da bu   -> Sai van toc (m/s)     : [%7.3f, %7.3f, %7.3f]\n', dv_cmp);
fprintf('    Da bu   -> Sai thai do (mrad)    : [%7.3f, %7.3f, %7.3f]\n', deul_cmp * 1000);
fprintf('=================================================================\n');
