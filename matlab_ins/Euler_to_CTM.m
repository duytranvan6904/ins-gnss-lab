function C = Euler_to_CTM(eul)
%Euler_to_CTM - Chuyển đổi bộ góc Euler (roll, pitch, yaw) sang ma trận
%cosin chỉ hướng CTM (Coordinate Transformation Matrix).
%
% Tham chiếu: Paul D. Groves (2nd Ed.), Mục 2.2.2, Công thức (2.22).
% Lưu ý quy ước của Groves:
%   - C = Euler_to_CTM([phi; theta; psi]) trả về C_beta^alpha (từ hệ tham
%     chiếu beta sang hệ đối tượng alpha), tương ứng (2.22).
%   - Khi biểu diễn thái độ C_b^n (biến đổi vector từ Body b -> NED n)
%     như trong (2.24), ta dùng chuyển vị: C_b_n = Euler_to_CTM(eul_nb)'.
%
% Đầu vào:
%   eul   Vector [phi; theta; psi] theo thứ tự Roll, Pitch, Yaw (rad)
%
% Đầu ra:
%   C     Ma trận CTM 3x3 trực chuẩn (C_beta^alpha)

sin_phi   = sin(eul(1)); cos_phi   = cos(eul(1));
sin_theta = sin(eul(2)); cos_theta = cos(eul(2));
sin_psi   = sin(eul(3)); cos_psi   = cos(eul(3));

% Công thức (2.22): Thứ tự quay Yaw (psi) -> Pitch (theta) -> Roll (phi)
C = zeros(3, 3);
C(1,1) =  cos_theta * cos_psi;
C(1,2) =  cos_theta * sin_psi;
C(1,3) = -sin_theta;
C(2,1) = -cos_phi * sin_psi + sin_phi * sin_theta * cos_psi;
C(2,2) =  cos_phi * cos_psi + sin_phi * sin_theta * sin_psi;
C(2,3) =  sin_phi * cos_theta;
C(3,1) =  sin_phi * sin_psi + cos_phi * sin_theta * cos_psi;
C(3,2) = -sin_phi * cos_psi + cos_phi * sin_theta * sin_psi;
C(3,3) =  cos_phi * cos_theta;
end
