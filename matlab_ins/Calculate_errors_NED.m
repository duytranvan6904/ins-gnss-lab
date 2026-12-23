function [delta_r_eb_n, delta_v_eb_n, delta_eul_nb_n] = Calculate_errors_NED( ...
    est_L_b, est_lambda_b, est_h_b, est_v_eb_n, est_C_b_n, ...
    true_L_b, true_lambda_b, true_h_b, true_v_eb_n, true_C_b_n)
%Calculate_errors_NED - Tính sai số vị trí, vận tốc và thái độ của giải pháp
%định vị trong hệ NED so với giá trị tham chiếu (truth).
%
% Tham chiếu: Paul D. Groves (2nd Ed.), Mục 2.4.3 & Mục 5.7:
%   - Chuyển đổi sai số đường cong -> mét theo ma trận Jacobian (2.119)
%   - Sai số thái độ dạng CTM (5.109) và góc nhỏ (5.111)
%
% Đầu vào:
%   est_...   Nghiệm ước lượng từ INS (L, lambda, h, v_eb_n, C_b_n)
%   true_...  Giá trị thực (Ground Truth)
%
% Đầu ra:
%   delta_r_eb_n    Sai số vị trí trong hệ NED [dN; dE; dD] (m)
%   delta_v_eb_n    Sai số vận tốc trong hệ NED [dvN; dvE; dvD] (m/s)
%   delta_eul_nb_n  Sai số thái độ theo 3 trục NED [dPhi; dTheta; dPsi] (rad)

% Công thức (2.119) / (5.108): Đổi sai số vĩ/kinh độ (rad) sang mét trong NED
[R_N, R_E] = Radii_of_curvature(true_L_b);
delta_r_eb_n = zeros(3, 1);
delta_r_eb_n(1,1) = (est_L_b - true_L_b) * (R_N + true_h_b);
delta_r_eb_n(2,1) = (est_lambda_b - true_lambda_b) * (R_E + true_h_b) * cos(true_L_b);
delta_r_eb_n(3,1) = -(est_h_b - true_h_b);  % D hướng xuống, h hướng lên

% Công thức (5.107): Sai số vận tốc
delta_v_eb_n = est_v_eb_n - true_v_eb_n;

% Công thức (5.109) & (5.111): delta_C_b^n = C~_b^n * (C_b^n)' ≈ I - [delta_psi_nb^n^]
delta_C_b_n = est_C_b_n * true_C_b_n';
delta_eul_nb_n = -CTM_to_Euler(delta_C_b_n);
end
