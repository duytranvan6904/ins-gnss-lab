function [R_N, R_E] = Radii_of_curvature(L)
%Radii_of_curvature - Tính bán kính cong kinh tuyến (R_N) và bán kính cong
%ngang (R_E) trên bề mặt Ellipsoid WGS84 tại vĩ độ trắc địa L.
%
% Tham chiếu: Paul D. Groves (2nd Ed.), Mục 2.4.2, Công thức (2.105), (2.106).
%
% Đầu vào:
%   L     Vĩ độ trắc địa (geodetic latitude), đơn vị rad
%
% Đầu ra:
%   R_N   Bán kính cong kinh tuyến (hướng Bắc-Nam), đơn vị m
%   R_E   Bán kính cong ngang / prime vertical (hướng Đông-Tây), đơn vị m

% Hằng số Ellipsoid WGS84 (Bảng 2.1)
R_0 = 6378137.0;          % Bán kính xích đạo a (m)
e   = 0.0818191908425;    % Độ lệch tâm chính (eccentricity)

% Biến trung gian: 1 - e^2 * sin^2(L)
temp = 1 - (e * sin(L))^2;

% Công thức (2.105): R_N(L) = R_0*(1 - e^2) / (1 - e^2*sin^2(L))^(3/2)
R_N = R_0 * (1 - e^2) / temp^1.5;

% Công thức (2.106): R_E(L) = R_0 / sqrt(1 - e^2*sin^2(L))
R_E = R_0 / sqrt(temp);
end
