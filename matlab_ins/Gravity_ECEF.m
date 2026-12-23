function g = Gravity_ECEF(r_eb_e)
%Gravity_ECEF - Tính gia tốc trọng trường (acceleration due to gravity)
%biểu diễn trong hệ trục ECEF.
%
% Tham chiếu: Paul D. Groves (2nd Ed.), Mục 2.4.7:
%   - Gia tốc hấp dẫn thuần túy (gravitation) với hài bậc J2: (2.142)
%   - Cộng gia tốc ly tâm do Trái Đất tự quay (centrifugal): (2.133)
%
% Đầu vào:
%   r_eb_e  Vị trí Cartesian trong hệ ECEF [x; y; z] (m)
%
% Đầu ra:
%   g       Gia tốc trọng trường g_b^e = [gx; gy; gz] (m/s^2)

% Hằng số WGS84 (Bảng 2.1 và Mục 2.4.6 - 2.4.7)
R_0      = 6378137.0;        % Bán kính xích đạo (m)
mu       = 3.986004418E14;   % Hằng số hấp dẫn Trái Đất (m^3/s^2)
J_2      = 1.082627E-3;      % Hệ số hài bậc 2 độ dẹt Trái Đất
omega_ie = 7.292115E-5;      % Tốc độ góc tự quay Trái Đất (rad/s)

mag_r = sqrt(r_eb_e' * r_eb_e);

if mag_r == 0
    g = [0; 0; 0];
else
    % Thành phần hấp dẫn (2.142)
    z_scale = 5 * (r_eb_e(3) / mag_r)^2;
    gamma = -mu / mag_r^3 * (r_eb_e + 1.5 * J_2 * (R_0 / mag_r)^2 * ...
        [(1 - z_scale) * r_eb_e(1); ...
         (1 - z_scale) * r_eb_e(2); ...
         (3 - z_scale) * r_eb_e(3)]);

    % Cộng gia tốc ly tâm hướng ra ngoài trục quay z_e theo (2.133):
    % g_b^e = gamma_ib^e + omega_ie^2 * diag(1, 1, 0) * r_eb^e
    g = zeros(3, 1);
    g(1:2,1) = gamma(1:2) + omega_ie^2 * r_eb_e(1:2);
    g(3,1)   = gamma(3);
end
end
