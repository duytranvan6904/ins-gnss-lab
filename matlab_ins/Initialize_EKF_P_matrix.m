function P_matrix = Initialize_EKF_P_matrix(KF_config)
%Initialize_EKF_P_matrix - Khởi tạo ma trận hiệp phương sai sai số P_0 (15x15)
%cho bộ lọc Kalman mở rộng (EKF) tích hợp INS/GNSS (Chương 3 & Chương 14).
%
% Thứ tự 15 trạng thái sai số chuẩn của Groves (Mục 14.2):
%   x(1:3)   : delta_psi (Sai số thái độ 3 trục, rad)
%   x(4:6)   : delta_v   (Sai số vận tốc 3 trục, m/s)
%   x(7:9)   : delta_r   (Sai số vị trí: mét nếu ECEF/LTP, hoặc [dL; dlambda; dh] nếu NED)
%   x(10:12) : b_a       (Ước lượng sai số bias Accelerometer, m/s^2)
%   x(13:15) : b_g       (Ước lượng sai số bias Gyro, rad/s)
%
% Tham chiếu: Paul D. Groves (2nd Ed.):
%   - Khởi tạo hiệp phương sai tổng quát: Mục 3.2.1 & 14.2.8
%   - Ma trận đường chéo đơn giản: Initialize_LC_P_matrix (Mục 14.2.8)
%   - Hiệp phương sai CÓ TƯƠNG QUAN do Leveling (rất quan trọng!): (14.93) - (14.95)
%   - Đổi phương sai vị trí mét -> tọa độ đường cong (NED): (2.119) & (14.92)
%
% Đầu vào:
%   KF_config   Struct cấu hình khởi tạo:
%     .mode              'diagonal' (mặc định) hoặc 'correlated_leveling'
%     .frame             'NED' hoặc 'ECEF'
%     .init_att_unc      Độ bất định thái độ [3x1] hoặc vô hướng (rad) - dùng cho 'diagonal'
%     .init_hdg_unc      Độ bất định Heading sigma_delta_psi (rad) - dùng cho 'correlated_leveling'
%     .init_vel_unc      Độ bất định vận tốc [3x1] hoặc vô hướng (m/s)
%     .init_pos_unc      Độ bất định vị trí theo mét [3x1] hoặc vô hướng (m)
%     .init_b_a_unc      Độ bất định bias Accel sigma_ba (m/s^2)
%     .init_b_g_unc      Độ bất định bias Gyro sigma_bg (rad/s)
%     .curvilinear_pos   true nếu state vị trí x(7:9) là [dL; dlambda; dh] (mặc định false = mét)
%     .L_b, .h_b         Vĩ độ (rad) và độ cao (m) (cần nếu curvilinear_pos = true)
%     .f_ib_b            Lực riêng đo được lúc Leveling [3x1] (m/s^2) (cần cho correlated_leveling)
%     .eul_nb            [phi_nb; theta_nb; psi_nb] (rad) (cần cho correlated_leveling)
%     .C_b_gamma         Ma trận C_b^n (nếu NED) hoặc C_b^e (nếu ECEF)
%
% Đầu ra:
%   P_matrix           Ma trận hiệp phương sai khởi tạo 15x15 đối xứng xác định dương

if ~isfield(KF_config, 'mode'),            KF_config.mode = 'diagonal'; end
if ~isfield(KF_config, 'frame'),           KF_config.frame = 'NED'; end
if ~isfield(KF_config, 'curvilinear_pos'), KF_config.curvilinear_pos = false; end

% Chuẩn hóa đầu vào vô hướng -> vector [3x1]
vel_unc = to_vec3(KF_config.init_vel_unc);
pos_unc = to_vec3(KF_config.init_pos_unc);
ba_unc  = to_vec3(KF_config.init_b_a_unc);
bg_unc  = to_vec3(KF_config.init_b_g_unc);

P_matrix = zeros(15, 15);

% 1. Khởi tạo khối Vận tốc x(4:6) & Gyro Bias x(13:15) (Mục 14.2.8)
P_matrix(4:6,   4:6)   = diag(vel_unc.^2);
P_matrix(13:15, 13:15) = diag(bg_unc.^2);

% 2. Khởi tạo khối Vị trí x(7:9)
P_pos_m = diag(pos_unc.^2);
if KF_config.curvilinear_pos && strcmpi(KF_config.frame, 'NED')
    % Công thức (2.119) & (14.92): T_r(n)^p chuyển sai số mét -> (rad, rad, m)
    [R_N, R_E] = Radii_of_curvature(KF_config.L_b);
    T_rn_p = diag([1 / (R_N + KF_config.h_b), ...
                   1 / ((R_E + KF_config.h_b) * cos(KF_config.L_b)), ...
                   -1]);
    P_matrix(7:9, 7:9) = T_rn_p * P_pos_m * T_rn_p';
else
    P_matrix(7:9, 7:9) = P_pos_m;
end

% 3. Khởi tạo khối Thái độ x(1:3) và Accel Bias x(10:12)
if strcmpi(KF_config.mode, 'diagonal')
    % Chế độ đường chéo độc lập (giống Initialize_LC_P_matrix.m của Groves)
    att_unc = to_vec3(KF_config.init_att_unc);
    P_matrix(1:3,   1:3)   = diag(att_unc.^2);
    P_matrix(10:12, 10:12) = diag(ba_unc.^2);

elseif strcmpi(KF_config.mode, 'correlated_leveling')
    % Chế độ đầy đủ TƯƠNG QUAN từ Leveling theo Công thức (14.93) - (14.95)!
    % Giải thích vật lý: khi Leveling dùng Accel, sai số bias Accel b_a gây ra
    % sai số góc nghiêng Roll/Pitch tương ứng -> tạo tương quan chéo khác 0
    % giữa P(1:3, 10:12) và P(10:12, 1:3) trong EKF!
    f_x = KF_config.f_ib_b(1);
    f_y = KF_config.f_ib_b(2);
    f_z = KF_config.f_ib_b(3);
    f_yz   = sqrt(f_y^2 + f_z^2);
    f_xyz2 = f_x^2 + f_y^2 + f_z^2;

    % Ma trận A [6 x 4] ánh xạ [ba_x; ba_y; ba_z; delta_psi_hdg] -> [d_phi; d_theta; d_psi; ba_x; ba_y; ba_z]
    % theo Công thức (14.93) và (14.95):
    A = [                    0,         f_z / f_yz^2,        -f_y / f_yz^2, 0; ...
          f_yz / f_xyz2, -f_x*f_y / (f_xyz2*f_yz), -f_x*f_z / (f_xyz2*f_yz), 0; ...
                             0,                    0,                    0, 1; ...
                             1,                    0,                    0, 0; ...
                             0,                    1,                    0, 0; ...
                             0,                    0,                    1, 0];

    % Ma trận T_psi^omega [3x3] từ (2.59) / (14.94): đổi sai số Euler -> sai số góc nhỏ trong Body
    phi   = KF_config.eul_nb(1);
    theta = KF_config.eul_nb(2);
    T_psi_w = [1,           0,             -sin(theta); ...
               0,  cos(phi),   sin(phi) * cos(theta); ...
               0, -sin(phi),   cos(phi) * cos(theta)];

    % Biến đổi khối trên từ Body -> hệ tham chiếu gamma (n hoặc e) bằng C_b^gamma
    C_b_gamma = KF_config.C_b_gamma;
    M_top = [C_b_gamma * T_psi_w, zeros(3); ...
                        zeros(3),   eye(3)];

    % Hiệp phương sai đầu vào [sigma_ba^2 * I_3, 0; 0, sigma_hdg^2]
    Sigma_in = blkdiag(diag(ba_unc.^2), KF_config.init_hdg_unc^2);

    % Công thức (14.95): P_{att, ba} = M_top * A * Sigma_in * A' * M_top'
    % Lưu ý: Do A là ma trận [6x4] nên khối này có hạng 4 (nửa xác định dương).
    % Khi chạy EKF thực tế có dùng phân rã Cholesky, ta cộng thêm phương sai
    % nhiễu đo trong quá trình Leveling (nếu có) hoặc jitter nhỏ 1e-12 trên khối góc.
    P_att_ba = M_top * A * Sigma_in * A' * M_top';
    if isfield(KF_config, 'level_noise_unc') && KF_config.level_noise_unc > 0
        P_att_ba(1:2, 1:2) = P_att_ba(1:2, 1:2) + eye(2) * KF_config.level_noise_unc^2;
    else
        P_att_ba(1:3, 1:3) = P_att_ba(1:3, 1:3) + eye(3) * 1e-12;
    end

    % Gán các khối tương ứng vào P_matrix (bao gồm cả khối tương quan chéo!)
    P_matrix(1:3,   1:3)   = P_att_ba(1:3, 1:3);
    P_matrix(1:3,   10:12) = P_att_ba(1:3, 4:6);
    P_matrix(10:12, 1:3)   = P_att_ba(4:6, 1:3);
    P_matrix(10:12, 10:12) = P_att_ba(4:6, 4:6);
else
    error('Initialize_EKF_P_matrix: mode không hợp lệ (chọn diagonal hoặc correlated_leveling).');
end

% Đảm bảo đối xứng tuyệt đối tránh sai số làm tròn số thực
P_matrix = 0.5 * (P_matrix + P_matrix');
end

function out = to_vec3(v)
    if isscalar(v)
        out = [1; 1; 1] * v;
    else
        out = reshape(v, 3, 1);
    end
end
