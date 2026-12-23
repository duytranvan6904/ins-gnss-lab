function [meas_f_ib_b, meas_omega_ib_b, quant_residuals] = IMU_model(tor_i, ...
    true_f_ib_b, true_omega_ib_b, IMU_errors, old_quant_residuals)
%IMU_model - Mô phỏng đầu ra thực tế của khối cảm biến quán tính IMU
%(Accelerometer & Gyro) với đầy đủ các nguồn sai số hệ thống và nhiễu trắng.
%
% Tham chiếu: Paul D. Groves (2nd Ed.), Mục 4.4.6, Công thức (4.16), (4.17).
%
% Đầu vào:
%   tor_i                Chu kỳ lấy mẫu IMU (s)
%   true_f_ib_b          Lực riêng thật (m/s^2), [3x1]
%   true_omega_ib_b      Tốc độ góc thật (rad/s), [3x1]
%   IMU_errors           Struct chứa các tham số sai số IMU:
%     .b_a                   Bias gia tốc kế (m/s^2), [3x1]
%     .b_g                   Bias con quay (rad/s), [3x1]
%     .M_a                   Ma trận sai số hệ số tỷ lệ & xuyên trục Accel [3x3]
%     .M_g                   Ma trận sai số hệ số tỷ lệ & xuyên trục Gyro [3x3]
%     .G_g                   Ma trận độ nhạy gia tốc (g-dependent bias) Gyro [3x3] (rad*s/m)
%     .accel_noise_root_PSD  Mật độ phổ nhiễu Accel (m / s^1.5)
%     .gyro_noise_root_PSD   Mật độ phổ nhiễu Gyro (rad / s^0.5)
%     .accel_quant_level     Mức lượng tử hóa Accel (m/s^2, 0 nếu bỏ qua)
%     .gyro_quant_level      Mức lượng tử hóa Gyro (rad/s, 0 nếu bỏ qua)
%   old_quant_residuals  Phần dư lượng tử hóa từ chu kỳ trước [6x1]
%
% Đầu ra:
%   meas_f_ib_b          Lực riêng đo được từ Accel (m/s^2), [3x1]
%   meas_omega_ib_b      Tốc độ góc đo được từ Gyro (rad/s), [3x1]
%   quant_residuals      Phần dư lượng tử hóa tích lũy cho chu kỳ sau [6x1]

if nargin < 5 || isempty(old_quant_residuals)
    old_quant_residuals = zeros(6, 1);
end

% Tạo nhiễu trắng rời rạc từ mật độ phổ công suất (PSD): sigma = root_PSD / sqrt(tor_i)
if tor_i > 0
    accel_noise = randn(3, 1) * IMU_errors.accel_noise_root_PSD / sqrt(tor_i);
    gyro_noise  = randn(3, 1) * IMU_errors.gyro_noise_root_PSD  / sqrt(tor_i);
else
    accel_noise = zeros(3, 1);
    gyro_noise  = zeros(3, 1);
end

% Công thức (4.16): f~_ib^b = b_a + (I_3 + M_a)*f_ib^b + w_a
uq_f_ib_b = IMU_errors.b_a + (eye(3) + IMU_errors.M_a) * true_f_ib_b + accel_noise;

% Công thức (4.17): omega~_ib^b = b_g + (I_3 + M_g)*omega_ib^b + G_g*f_ib^b + w_g
uq_omega_ib_b = IMU_errors.b_g + (eye(3) + IMU_errors.M_g) * true_omega_ib_b + ...
    IMU_errors.G_g * true_f_ib_b + gyro_noise;

quant_residuals = zeros(6, 1);

% Lượng tử hóa đầu ra Accelerometer (bảo toàn phần dư tích lũy)
if IMU_errors.accel_quant_level > 0
    meas_f_ib_b = IMU_errors.accel_quant_level * round((uq_f_ib_b + ...
        old_quant_residuals(1:3)) / IMU_errors.accel_quant_level);
    quant_residuals(1:3,1) = uq_f_ib_b + old_quant_residuals(1:3) - meas_f_ib_b;
else
    meas_f_ib_b = uq_f_ib_b;
end

% Lượng tử hóa đầu ra Gyro
if IMU_errors.gyro_quant_level > 0
    meas_omega_ib_b = IMU_errors.gyro_quant_level * round((uq_omega_ib_b + ...
        old_quant_residuals(4:6)) / IMU_errors.gyro_quant_level);
    quant_residuals(4:6,1) = uq_omega_ib_b + old_quant_residuals(4:6) - meas_omega_ib_b;
else
    meas_omega_ib_b = uq_omega_ib_b;
end
end
