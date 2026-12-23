function [est_L_b, est_lambda_b, est_h_b, est_v_eb_n, est_C_b_n] = ...
    Initialize_NED(L_b, lambda_b, h_b, v_eb_n, C_b_n, initialization_errors)
%Initialize_NED - Khởi tạo trạng thái vị trí đường cong, vận tốc và thái độ
%trong hệ NED bằng cách cộng sai số khởi tạo vào giá trị thật (dùng cho mô phỏng).
%
% Tham chiếu: Paul D. Groves (2nd Ed.), Mục 2.4.3, 5.6.1 & 5.7:
%   - Chuyển sai số vị trí mét -> (L, lambda, h): (2.119)
%   - Sai số thái độ dạng CTM & góc nhỏ: (5.109), (5.111)
%
% Đầu vào:
%   L_b, lambda_b, h_b     Vị trí thật (rad, rad, m)
%   v_eb_n                 Vận tốc thật trong hệ NED (m/s), [3x1]
%   C_b_n                  Ma trận thái độ thật Body -> NED [3x3]
%   initialization_errors  Struct sai số khởi tạo:
%     .delta_r_eb_n          Sai số vị trí theo NED [dN; dE; dD] (m)
%     .delta_v_eb_n          Sai số vận tốc theo NED [dvN; dvE; dvD] (m/s)
%     .delta_eul_nb_n        Sai số thái độ theo 3 trục NED (rad)
%
% Đầu ra:
%   est_L_b, est_lambda_b, est_h_b, est_v_eb_n, est_C_b_n

% Khởi tạo vị trí đường cong bằng ma trận Jacobian (2.119)
[R_N, R_E] = Radii_of_curvature(L_b);
est_L_b      = L_b + initialization_errors.delta_r_eb_n(1) / (R_N + h_b);
est_lambda_b = lambda_b + initialization_errors.delta_r_eb_n(2) / ((R_E + h_b) * cos(L_b));
est_h_b      = h_b - initialization_errors.delta_r_eb_n(3);

% Khởi tạo vận tốc
est_v_eb_n = v_eb_n + initialization_errors.delta_v_eb_n;

% Khởi tạo thái độ theo (5.109) & (5.111):
% delta_C_b^n ≈ I + [delta_psi_nb^n^] = Euler_to_CTM(-delta_eul_nb_n)
delta_C_b_n = Euler_to_CTM(-initialization_errors.delta_eul_nb_n);
est_C_b_n   = delta_C_b_n * C_b_n;
end
