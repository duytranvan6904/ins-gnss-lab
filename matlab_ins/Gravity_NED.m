function g = Gravity_NED(L_b, h_b)
%Gravity_NED - Tính gia tốc trọng trường trong hệ trục cục bộ NED
%(North, East, Down) theo mô hình WGS84 Somigliana và hiệu chỉnh độ cao.
%
% Tham chiếu: Paul D. Groves (2nd Ed.), Mục 2.4.7:
%   - Trọng lực bề mặt Ellipsoid Somigliana: (2.134)
%   - Hiệu chỉnh theo độ cao cho thành phần Down: (2.139)
%   - Thành phần North do độ dẹt trường trọng lực theo độ cao: (2.140)
%
% Đầu vào:
%   L_b   Vĩ độ trắc địa (rad)
%   h_b   Độ cao trắc địa trên Ellipsoid (m)
%
% Đầu ra:
%   g     Gia tốc trọng trường g_b^n = [g_N; g_E; g_D] (m/s^2)

% Hằng số WGS84
R_0      = 6378137.0;
R_P      = 6356752.31425;
e        = 0.0818191908425;
f        = 1 / 298.257223563;
mu       = 3.986004418E14;
omega_ie = 7.292115E-5;

% Công thức (2.134): Mô hình Somigliana trên mặt Ellipsoid (h = 0)
sinsqL = sin(L_b)^2;
g_0 = 9.7803253359 * (1 + 0.001931853 * sinsqL) / sqrt(1 - e^2 * sinsqL);

g = zeros(3, 1);

% Công thức (2.140): Thành phần hướng Bắc (rất nhỏ, bằng 0 tại h_b = 0)
g(1,1) = -8.08E-9 * h_b * sin(2 * L_b);

% Thành phần hướng Đông bằng 0 trên Ellipsoid chuẩn đối xứng trục
g(2,1) = 0;

% Công thức (2.139): Thành phần hướng Xuống (Down) theo vĩ độ và độ cao
g(3,1) = g_0 * (1 - (2 / R_0) * (1 + f * (1 - 2 * sinsqL) + ...
    (omega_ie^2 * R_0^2 * R_P / mu)) * h_b + (3 * h_b^2 / R_0^2));
end
