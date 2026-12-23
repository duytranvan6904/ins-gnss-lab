function [L_b, lambda_b, h_b, v_eb_n, C_b_n] = Nav_equations_NED(tor_i, ...
    old_L_b, old_lambda_b, old_h_b, old_v_eb_n, old_C_b_n, f_ib_b, omega_ib_b)
%Nav_equations_NED - Thực hiện 1 chu kỳ giải thuật dẫn đường quán tính
%độ chính xác cao trong hệ cục bộ NED (Fig. 5.8 - Groves).
%
% Tham chiếu: Paul D. Groves (2nd Ed.), Mục 5.4 & Mục 5.5:
%   - Bố trí thứ tự Fig. 5.8: Biến đổi lực riêng (5.86) -> Vận tốc (5.54)
%     -> Vị trí h -> L -> lambda (5.56) -> Cập nhật thái độ sau cùng (5.77)
%     để tận dụng được giá trị trung bình của Transport Rate omega_en^n!
%
% Đầu vào:
%   tor_i         Chu kỳ lấy mẫu / tích phân của IMU (s)
%   old_L_b       Vĩ độ trắc địa đầu chu kỳ (rad)
%   old_lambda_b  Kinh độ đầu chu kỳ (rad)
%   old_h_b       Độ cao Ellipsoid đầu chu kỳ (m)
%   old_v_eb_n    Vận tốc trong hệ NED đầu chu kỳ [v_N; v_E; v_D] (m/s)
%   old_C_b_n     Ma trận thái độ Body -> NED đầu chu kỳ [3x3]
%   f_ib_b        Lực riêng đo từ Accelerometer trong hệ Body (m/s^2)
%   omega_ib_b    Tốc độ góc đo từ Gyro trong hệ Body (rad/s)
%
% Đầu ra:
%   L_b, lambda_b, h_b  Tọa độ đường cong mới (rad, rad, m)
%   v_eb_n              Vận tốc NED mới (m/s)
%   C_b_n               Ma trận thái độ Body -> NED mới [3x3]

omega_ie = 7.292115E-5;  % Tốc độ tự quay Trái Đất (rad/s)

% ======================== 0. BƯỚC CHUẨN BỊ ===============================
alpha_ib_b = omega_ib_b * tor_i;
mag_alpha  = sqrt(alpha_ib_b' * alpha_ib_b);
Alpha_ib_b = Skew_symmetric(alpha_ib_b);

% Công thức (2.123): Tốc độ quay Trái Đất biểu diễn trong hệ NED
omega_ie_n = omega_ie * [cos(old_L_b); 0; -sin(old_L_b)];

% Công thức (5.44): Transport rate (do chuyển động trên mặt cong Ellipsoid)
[old_R_N, old_R_E] = Radii_of_curvature(old_L_b);
old_omega_en_n = [ old_v_eb_n(2) / (old_R_E + old_h_b); ...
                  -old_v_eb_n(1) / (old_R_N + old_h_b); ...
                  -old_v_eb_n(2) * tan(old_L_b) / (old_R_E + old_h_b)];

% =========== 1. BIẾN ĐỔI LỰC RIÊNG (SPECIFIC FORCE TRANSFORM) ============
% Thực hiện trước khi cập nhật C_b_n để phù hợp kiến trúc Fig. 5.8, dùng (5.84) & (5.86)
if mag_alpha > 1.E-8
    ave_C_b_n = old_C_b_n * (eye(3) + ...
        ((1 - cos(mag_alpha)) / mag_alpha^2) * Alpha_ib_b + ...
        ((1 - sin(mag_alpha) / mag_alpha) / mag_alpha^2) * (Alpha_ib_b * Alpha_ib_b)) ...
        - 0.5 * Skew_symmetric(old_omega_en_n + omega_ie_n) * old_C_b_n * tor_i;
else
    ave_C_b_n = old_C_b_n - ...
        0.5 * Skew_symmetric(old_omega_en_n + omega_ie_n) * old_C_b_n * tor_i;
end

% Chiếu lực riêng sang hệ NED theo (5.86)
f_ib_n = ave_C_b_n * f_ib_b;

% ================= 2. CẬP NHẬT VẬN TỐC (VELOCITY UPDATE) =================
% Công thức (5.54): v_eb^n(+) = v_eb^n(-) + [f_ib^n + g_b^n - (Omega_en^n + 2*Omega_ie^n)*v_eb^n(-)]*tor_i
% Chú ý hệ số 2 trước omega_ie_n (Coriolis), hệ số 1 trước omega_en_n (xoay trục chiếu NED)
v_eb_n = old_v_eb_n + tor_i * (f_ib_n + Gravity_NED(old_L_b, old_h_b) - ...
    Skew_symmetric(old_omega_en_n + 2 * omega_ie_n) * old_v_eb_n);

% ============ 3. CẬP NHẬT VỊ TRÍ ĐƯỜNG CONG (POSITION UPDATE) ============
% Công thức (5.56): Phải tính đúng thứ tự h_b -> L_b -> lambda_b
h_b = old_h_b - 0.5 * tor_i * (old_v_eb_n(3) + v_eb_n(3));

L_b = old_L_b + 0.5 * tor_i * (old_v_eb_n(1) / (old_R_N + old_h_b) + ...
    v_eb_n(1) / (old_R_N + h_b));

[R_N, R_E] = Radii_of_curvature(L_b);

lambda_b = old_lambda_b + 0.5 * tor_i * (old_v_eb_n(2) / ((old_R_E + old_h_b) * cos(old_L_b)) + ...
    v_eb_n(2) / ((R_E + h_b) * cos(L_b)));

% ================= 4. CẬP NHẬT THÁI ĐỘ (ATTITUDE UPDATE) =================
% Tính Transport rate cuối chu kỳ omega_en^n(+) theo (5.44)
omega_en_n = [ v_eb_n(2) / (R_E + h_b); ...
              -v_eb_n(1) / (R_N + h_b); ...
              -v_eb_n(2) * tan(L_b) / (R_E + h_b)];

% Công thức Rodrigues (5.73) cho quay tương đối của IMU trong không gian quán tính
if mag_alpha > 1.E-8
    C_new_old = eye(3) + (sin(mag_alpha) / mag_alpha) * Alpha_ib_b + ...
        ((1 - cos(mag_alpha)) / mag_alpha^2) * (Alpha_ib_b * Alpha_ib_b);
else
    C_new_old = eye(3) + Alpha_ib_b;
end

% Công thức (5.77): Dùng trung bình 0.5*(old_omega_en_n + omega_en_n) và omega_ie_n
C_b_n = (eye(3) - Skew_symmetric(omega_ie_n + 0.5 * omega_en_n + ...
    0.5 * old_omega_en_n) * tor_i) * old_C_b_n * C_new_old;
end
