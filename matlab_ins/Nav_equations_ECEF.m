function [r_eb_e, v_eb_e, C_b_e] = Nav_equations_ECEF(tor_i, old_r_eb_e, ...
    old_v_eb_e, old_C_b_e, f_ib_b, omega_ib_b)
%Nav_equations_ECEF - Thực hiện 1 chu kỳ giải thuật dẫn đường quán tính
%độ chính xác cao trong hệ tọa độ ECEF (Strapdown INS Mechanization).
%
% Tham chiếu: Paul D. Groves (2nd Ed.), Mục 5.3 & Mục 5.5:
%   1) Cập nhật thái độ C_b^e dùng công thức Rodrigues (5.73) & (5.75)
%   2) Biến đổi lực riêng f_ib^b -> f_ib^e dùng ma trận trung bình (5.84), (5.85)
%   3) Cập nhật vận tốc v_eb^e bù trọng lực g_b^e và Coriolis (5.36)
%   4) Cập nhật vị trí Cartesian r_eb^e bằng tích phân hình thang (5.38)
%
% Đầu vào:
%   tor_i       Chu kỳ lấy mẫu / tích phân của IMU (s)
%   old_r_eb_e  Vị trí ECEF ở đầu chu kỳ (m), [3x1]
%   old_v_eb_e  Vận tốc ECEF ở đầu chu kỳ (m/s), [3x1]
%   old_C_b_e   Ma trận thái độ Body -> ECEF ở đầu chu kỳ, [3x3]
%   f_ib_b      Lực riêng trung bình đo từ Accelerometer trong hệ Body (m/s^2)
%   omega_ib_b  Tốc độ góc trung bình đo từ Gyro trong hệ Body (rad/s)
%
% Đầu ra:
%   r_eb_e      Vị trí ECEF mới (m), [3x1]
%   v_eb_e      Vận tốc ECEF mới (m/s), [3x1]
%   C_b_e       Ma trận thái độ Body -> ECEF mới, [3x3]

% Tham số tự quay Trái Đất WGS84 (Mục 2.4.6)
omega_ie = 7.292115E-5;  % rad/s

% ================= 1. CẬP NHẬT THÁI ĐỘ (ATTITUDE UPDATE) =================
% Độ quay của Trái Đất trong khoảng tor_i theo (2.145)
alpha_ie = omega_ie * tor_i;
C_Earth = [ cos(alpha_ie), sin(alpha_ie), 0; ...
           -sin(alpha_ie), cos(alpha_ie), 0; ...
                        0,             0, 1];

% Vector gia số góc từ Gyro: alpha_ib^b = omega_ib^b * tor_i
alpha_ib_b = omega_ib_b * tor_i;
mag_alpha  = sqrt(alpha_ib_b' * alpha_ib_b);
Alpha_ib_b = Skew_symmetric(alpha_ib_b);

% Ma trận chuyển thái độ C_{b+}^{b-} theo công thức Rodrigues chính xác (5.73)
if mag_alpha > 1.E-8
    C_new_old = eye(3) + (sin(mag_alpha) / mag_alpha) * Alpha_ib_b + ...
        ((1 - cos(mag_alpha)) / mag_alpha^2) * (Alpha_ib_b * Alpha_ib_b);
else
    % Khai triển bậc 1 khi |alpha| rất nhỏ để tránh chia 0
    C_new_old = eye(3) + Alpha_ib_b;
end

% Công thức (5.75): C_b^e(+) = C_Earth * C_b^e(-) * C_{b+}^{b-}
C_b_e = C_Earth * old_C_b_e * C_new_old;

% =========== 2. BIẾN ĐỔI LỰC RIÊNG (SPECIFIC FORCE TRANSFORM) ============
% Tính ma trận thái độ trung bình ave_C_b_e trong khoảng tor_i theo (5.84) & (5.85)
if mag_alpha > 1.E-8
    ave_C_b_e = old_C_b_e * (eye(3) + ...
        ((1 - cos(mag_alpha)) / mag_alpha^2) * Alpha_ib_b + ...
        ((1 - sin(mag_alpha) / mag_alpha) / mag_alpha^2) * (Alpha_ib_b * Alpha_ib_b)) ...
        - 0.5 * Skew_symmetric([0; 0; alpha_ie]) * old_C_b_e;
else
    ave_C_b_e = old_C_b_e - 0.5 * Skew_symmetric([0; 0; alpha_ie]) * old_C_b_e;
end

% Chiếu lực riêng từ hệ Body sang hệ ECEF theo (5.85)
f_ib_e = ave_C_b_e * f_ib_b;

% ================= 3. CẬP NHẬT VẬN TỐC (VELOCITY UPDATE) =================
% Công thức (5.36): v_eb^e(+) = v_eb^e(-) + tor_i * (f_ib^e + g_b^e - 2*Omega_ie^e*v_eb^e(-))
% Lưu ý: Trọng lực Gravity_ECEF đã bao gồm gia tốc ly tâm (2.133)
v_eb_e = old_v_eb_e + tor_i * (f_ib_e + Gravity_ECEF(old_r_eb_e) - ...
    2 * Skew_symmetric([0; 0; omega_ie]) * old_v_eb_e);

% ================== 4. CẬP NHẬT VỊ TRÍ (POSITION UPDATE) =================
% Công thức (5.38): Tích phân hình thang vận tốc (vận tốc biến thiên tuyến tính)
r_eb_e = old_r_eb_e + 0.5 * tor_i * (v_eb_e + old_v_eb_e);
end
