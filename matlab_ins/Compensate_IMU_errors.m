function [est_f_ib_b, est_omega_ib_b] = Compensate_IMU_errors(meas_f_ib_b, ...
    meas_omega_ib_b, est_IMU_errors)
%Compensate_IMU_errors - Bù trừ các sai số hệ thống đã biết (từ hiệu chuẩn
%hoặc ước lượng ngược từ bộ lọc EKF) cho phép đo thô của IMU.
%
% Tham chiếu: Paul D. Groves (2nd Ed.), Mục 4.4.6, Công thức (4.19), (4.20).
%
% Đầu vào:
%   meas_f_ib_b      Lực riêng đo thô từ Accel (m/s^2), [3x1]
%   meas_omega_ib_b  Tốc độ góc đo thô từ Gyro (rad/s), [3x1]
%   est_IMU_errors   Struct ước lượng sai số (.b_a, .b_g, .M_a, .M_g, .G_g)
%
% Đầu ra:
%   est_f_ib_b       Lực riêng đã bù sai số f^_ib^b (m/s^2), [3x1]
%   est_omega_ib_b   Tốc độ góc đã bù sai số omega^_ib^b (rad/s), [3x1]

% Giá trị mặc định nếu người dùng chỉ truyền bias (M_a, M_g, G_g = 0)
if ~isfield(est_IMU_errors, 'M_a'), est_IMU_errors.M_a = zeros(3); end
if ~isfield(est_IMU_errors, 'M_g'), est_IMU_errors.M_g = zeros(3); end
if ~isfield(est_IMU_errors, 'G_g'), est_IMU_errors.G_g = zeros(3); end

% Công thức (4.19): f^_ib^b = (I_3 + M^_a)^(-1) * (f~_ib^b - b^_a)
est_f_ib_b = (eye(3) + est_IMU_errors.M_a) \ (meas_f_ib_b - est_IMU_errors.b_a);

% Công thức (4.20): omega^_ib^b = (I_3 + M^_g)^(-1) * (omega~_ib^b - b^_g - G^_g * f^_ib^b)
est_omega_ib_b = (eye(3) + est_IMU_errors.M_g) \ ...
    (meas_omega_ib_b - est_IMU_errors.b_g - est_IMU_errors.G_g * est_f_ib_b);
end
