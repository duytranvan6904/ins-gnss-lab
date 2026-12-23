function eul = CTM_to_Euler(C)
%CTM_to_Euler - Chuyển đổi ma trận CTM C_beta^alpha sang các góc Euler.
%
% Tham chiếu: Paul D. Groves (2nd Ed.), Mục 2.2.2, Công thức (2.23).
% Lưu ý: Nếu đầu vào là C_b^n (Body -> NED), truyền vào C_b_n' để khớp
% công thức (2.25) và cho ra [phi_nb; theta_nb; psi_nb].
%
% Đầu vào:
%   C     Ma trận CTM 3x3 (C_beta^alpha)
%
% Đầu ra:
%   eul   Vector [phi; theta; psi] = [roll; pitch; yaw] (rad)

% Công thức (2.23), kẹp giá trị asin trong [-1, 1] tránh lỗi số học
sin_theta = max(-1.0, min(1.0, -C(1,3)));

eul = zeros(3, 1);
eul(1,1) = atan2(C(2,3), C(3,3));   % Roll (phi)
eul(2,1) = asin(sin_theta);         % Pitch (theta = -asin(C(1,3)))
eul(3,1) = atan2(C(1,2), C(1,1));   % Yaw / Heading (psi)
end
