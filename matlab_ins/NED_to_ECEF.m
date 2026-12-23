function [r_eb_e, v_eb_e, C_b_e] = NED_to_ECEF(L_b, lambda_b, h_b, v_eb_n, C_b_n)
%NED_to_ECEF - Chuyển đổi vị trí đường cong (L, lambda, h), vận tốc và
%thái độ từ hệ cục bộ NED sang hệ ECEF.
%
% Tham chiếu: Paul D. Groves (2nd Ed.), Mục 2.4.3 & 2.5.2:
%   - Bán kính cong ngang R_E: (2.106)
%   - Đổi (L_b, lambda_b, h_b) -> r_eb^e: (2.112)
%   - Ma trận chuyển hệ C_e^n: (2.150)
%   - Biến đổi vận tốc & thái độ: (2.73), (2.15)
%
% Đầu vào:
%   L_b       Vĩ độ trắc địa (rad)
%   lambda_b  Kinh độ (rad)
%   h_b       Độ cao Ellipsoid (m)
%   v_eb_n    Vận tốc đối với ECEF, chiếu lên hệ NED [v_N; v_E; v_D] (m/s)
%   C_b_n     Ma trận thái độ Body -> NED
%
% Đầu ra:
%   r_eb_e    Vị trí Cartesian trong ECEF [x; y; z] (m)
%   v_eb_e    Vận tốc trong ECEF [vx; vy; vz] (m/s)
%   C_b_e     Ma trận thái độ Body -> ECEF

R_0 = 6378137.0;
e   = 0.0818191908425;

% Công thức (2.106): Bán kính cong ngang R_E
R_E = R_0 / sqrt(1 - (e * sin(L_b))^2);

% Công thức (2.112): Vị trí Cartesian ECEF
cos_lat  = cos(L_b);
sin_lat  = sin(L_b);
cos_long = cos(lambda_b);
sin_long = sin(lambda_b);

r_eb_e = [(R_E + h_b) * cos_lat * cos_long; ...
          (R_E + h_b) * cos_lat * sin_long; ...
          ((1 - e^2) * R_E + h_b) * sin_lat];

% Công thức (2.150): Ma trận chuyển trục ECEF -> NED (C_e^n)
C_e_n = [-sin_lat * cos_long, -sin_lat * sin_long,  cos_lat; ...
                   -sin_long,            cos_long,        0; ...
         -cos_lat * cos_long, -cos_lat * sin_long, -sin_lat];

% Công thức (2.73) & (2.15): Đổi vận tốc & thái độ từ NED -> ECEF qua C_n^e = (C_e^n)'
v_eb_e = C_e_n' * v_eb_n;
C_b_e  = C_e_n' * C_b_n;
end
