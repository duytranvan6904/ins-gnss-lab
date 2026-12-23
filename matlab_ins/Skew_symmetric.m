function A = Skew_symmetric(a)
%Skew_symmetric - Tính ma trận phản đối xứng [a^] từ vector 3 phần tử.
%
% Tham chiếu: Paul D. Groves (2nd Ed.), Chương 2, Công thức (2.50).
% Ký hiệu biến theo chuẩn MATLAB của tác giả.
%
% Đầu vào:
%   a   Vector cột/hàng 3 phần tử [a1; a2; a3]
%
% Đầu ra:
%   A   Ma trận phản đối xứng 3x3 sao cho A * b = cross(a, b)

% Công thức (2.50): [a^] = [0, -a3, a2; a3, 0, -a1; -a2, a1, 0]
A = [    0, -a(3),  a(2); ...
      a(3),     0, -a(1); ...
     -a(2),  a(1),     0];
end
