function [L_b, lambda_b, h_b, v_eb_n, C_b_n] = ECEF_to_NED(r_eb_e, v_eb_e, C_b_e)
%ECEF_to_NED - Chuyển đổi vị trí Cartesian, vận tốc và thái độ từ hệ ECEF
%sang hệ cục bộ NED sử dụng nghiệm giải tích đóng Borkowski.
%
% Tham chiếu: Paul D. Groves (2nd Ed.), Mục 2.4.3, 2.5.2 & Phụ lục C.2:
%   - Kinh độ lambda_b: (2.113)
%   - Nghiệm đóng Borkowski cho L_b, h_b: (C.29) - (C.38)
%   - Ma trận C_e^n: (2.150), chuyển vận tốc & thái độ: (2.73), (2.15)
%
% Đầu vào:
%   r_eb_e    Vị trí Cartesian trong ECEF [x; y; z] (m)
%   v_eb_e    Vận tốc trong ECEF [vx; vy; vz] (m/s)
%   C_b_e     Ma trận thái độ Body -> ECEF
%
% Đầu ra:
%   L_b       Vĩ độ trắc địa (rad)
%   lambda_b  Kinh độ (rad)
%   h_b       Độ cao Ellipsoid (m)
%   v_eb_n    Vận tốc chiếu trên hệ NED [v_N; v_E; v_D] (m/s)
%   C_b_n     Ma trận thái độ Body -> NED

R_0 = 6378137.0;
e   = 0.0818191908425;
R_P = R_0 * sqrt(1 - e^2);

% Công thức (2.113): Kinh độ 4 góc phần tư
lambda_b = atan2(r_eb_e(2), r_eb_e(1));

beta = sqrt(r_eb_e(1)^2 + r_eb_e(2)^2);

if beta < 1e-9
    % Điểm nằm trên trục cực (tránh chia 0 trong thuật toán Borkowski)
    L_b = sign(r_eb_e(3)) * (pi / 2);
    if r_eb_e(3) == 0, L_b = pi / 2; end
    h_b = abs(r_eb_e(3)) - R_P;
elseif abs(r_eb_e(3)) < 1e-9
    % Điểm nằm ngay trên mặt phẳng xích đạo
    L_b = 0;
    h_b = beta - R_0;
else
    % Nghiệm giải tích đóng Borkowski: (C.29) - (C.38)
    k1 = sqrt(1 - e^2) * abs(r_eb_e(3));
    k2 = e^2 * R_0;
    E  = (k1 - k2) / beta;
    F  = (k1 + k2) / beta;
    P  = 4/3 * (E * F + 1);
    Q  = 2 * (E^2 - F^2);
    D  = P^3 + Q^2;
    V  = nthroot(sqrt(D) - Q, 3) - nthroot(sqrt(D) + Q, 3);
    G  = 0.5 * (sqrt(E^2 + V) + E);
    T  = sqrt(G^2 + (F - V * G) / (2 * G - E)) - G;

    L_b = sign(r_eb_e(3)) * atan((1 - T^2) / (2 * T * sqrt(1 - e^2)));
    h_b = (beta - R_0 * T) * cos(L_b) + ...
          (r_eb_e(3) - sign(r_eb_e(3)) * R_0 * sqrt(1 - e^2)) * sin(L_b);
end

% Công thức (2.150): Ma trận C_e^n
cos_lat  = cos(L_b);  sin_lat  = sin(L_b);
cos_long = cos(lambda_b); sin_long = sin(lambda_b);
C_e_n = [-sin_lat * cos_long, -sin_lat * sin_long,  cos_lat; ...
                   -sin_long,            cos_long,        0; ...
         -cos_lat * cos_long, -cos_lat * sin_long, -sin_lat];

% Công thức (2.73) & (2.15)
v_eb_n = C_e_n * v_eb_e;
C_b_n  = C_e_n * C_b_e;
end
