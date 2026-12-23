function [est_C_b_n, est_eul_nb, align_unc] = Coarse_alignment_NED( ...
    f_ib_b_samples, omega_ib_b_samples, L_b, sigma_ba, sigma_bg)
%Coarse_alignment_NED - Tự căn chỉnh thô (Self-Alignment) xác định thái độ
%ban đầu từ chuỗi mẫu IMU khi phương tiện đứng yên trên mặt đất:
%   1) Leveling (căn bằng): dùng Accelerometer tính Roll (phi) và Pitch (theta)
%   2) Direct Gyrocompassing: dùng Gyro đo tự quay Trái Đất tính Heading (psi)
%
% Tham chiếu: Paul D. Groves (2nd Ed.), Mục 5.6.2:
%   - Phương trình cân bằng trọng lực (Leveling): (5.99) - (5.101)
%   - Phương trình sai số Leveling: (5.102)
%   - Phương trình la bàn con quay trực tiếp (Gyrocompassing): (5.103) - (5.105)
%   - Phương trình sai số Heading: (5.106)
%
% Đầu vào:
%   f_ib_b_samples      Ma trận [3 x N] các mẫu lực riêng khi đứng yên (m/s^2)
%   omega_ib_b_samples  Ma trận [3 x N] các mẫu tốc độ góc khi đứng yên (rad/s)
%   L_b                 (Tùy chọn) Vĩ độ (rad) để ước lượng phương sai sai số (5.106)
%   sigma_ba            (Tùy chọn) Độ lệch chuẩn bias Accel (m/s^2)
%   sigma_bg            (Tùy chọn) Độ lệch chuẩn bias Gyro (rad/s)
%
% Đầu ra:
%   est_C_b_n           Ma trận thái độ ước lượng Body -> NED [3x3]
%   est_eul_nb          Vector góc Euler ước lượng [phi_nb; theta_nb; psi_nb] (rad)
%   align_unc           Struct chứa giá trị trung bình đo và độ bất định phân tích:
%     .mean_f_ib_b        Trung bình lực riêng (m/s^2)
%     .mean_omega_ib_b    Trung bình tốc độ góc (rad/s)
%     .sigma_phi          Độ lệch chuẩn ước lượng Roll theo (5.102) (rad)
%     .sigma_theta        Độ lệch chuẩn ước lượng Pitch theo (5.102) (rad)
%     .sigma_psi          Độ lệch chuẩn ước lượng Heading theo (5.106) (rad)

omega_ie = 7.292115E-5; % Tốc độ quay Trái Đất (rad/s)

% Trung bình theo thời gian để giảm nhiễu trắng & rung động nhỏ (Mục 5.6.2)
mean_f = mean(f_ib_b_samples, 2);
mean_w = mean(omega_ib_b_samples, 2);

% ==================== BƯỚC 1: LEVELING (5.101) ===========================
% Khi đứng yên: f_ib^b = C_n^b * [0; 0; -g_D] -> không phụ thuộc vị trí hay g
f_x = mean_f(1); f_y = mean_f(2); f_z = mean_f(3);
f_yz = sqrt(f_y^2 + f_z^2);

est_theta_nb = atan(f_x / f_yz);         % Pitch theta_nb (rad)
est_phi_nb   = atan2(-f_y, -f_z);        % Roll phi_nb (rad, atan2 4 góc phần tư)

% =============== BƯỚC 2: DIRECT GYROCOMPASSING (5.105) ===================
% Tận dụng tính chất omega_ie^n có thành phần Đông bằng 0 (2.123)
w_x = mean_w(1); w_y = mean_w(2); w_z = mean_w(3);

sin_psi = -w_y * cos(est_phi_nb) + w_z * sin(est_phi_nb);
cos_psi =  w_x * cos(est_theta_nb) + ...
           w_y * sin(est_phi_nb) * sin(est_theta_nb) + ...
           w_z * cos(est_phi_nb) * sin(est_theta_nb);

est_psi_nb = atan2(sin_psi, cos_psi);    % Heading psi_nb (rad)

% Đóng gói góc Euler và chuyển sang ma trận C_b^n theo (2.24) = Euler_to_CTM'
est_eul_nb = [est_phi_nb; est_theta_nb; est_psi_nb];
est_C_b_n  = Euler_to_CTM(est_eul_nb)';

% ======== BƯỚC 3: ƯỚC LƯỢNG ĐỘ BẤT ĐỊNH KHỞI TẠO CHO EKF (5.102, 5.106) ==
align_unc.mean_f_ib_b     = mean_f;
align_unc.mean_omega_ib_b = mean_w;

if nargin >= 5
    f_xyz2 = f_x^2 + f_y^2 + f_z^2;
    g_est  = sqrt(f_xyz2);

    % Độ lệch chuẩn Pitch & Roll từ (5.102) với phương sai bias độc lập trên 3 trục
    var_theta = ((f_yz^2)^2 * sigma_ba^2 + (f_x * f_y)^2 * sigma_ba^2 + ...
                 (f_x * f_z)^2 * sigma_ba^2) / (f_xyz2 * f_yz)^2;
    var_phi   = (f_z^2 * sigma_ba^2 + f_y^2 * sigma_ba^2) / (f_yz^2)^2;

    align_unc.sigma_theta = sqrt(var_theta);
    align_unc.sigma_phi   = sqrt(var_phi);

    % Độ lệch chuẩn Heading từ (5.106):
    % delta_psi_nb = -(delta_f_y / g)*tan(L) + (delta_w_y / omega_ie)*sec(L)
    if abs(cos(L_b)) > 1e-4
        align_unc.sigma_psi = sqrt((sigma_ba / g_est * tan(L_b))^2 + ...
                                   (sigma_bg / omega_ie / cos(L_b))^2);
    else
        align_unc.sigma_psi = pi; % Không thể gyrocompass ở cực
    end
end
end
