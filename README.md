# Tài liệu & Mô phỏng Hệ thống Định vị Dẫn đường (INS / GNSS)

Thư mục học tập và nghiên cứu kỹ thuật nền tảng về hệ thống định vị dẫn đường theo giáo trình của **Paul D. Groves**.

## Nội dung trong thư mục

1. **Giáo trình gốc (PDF):**
   - `principles-of-gnss-inertial-and-multi-sensor-integrated-navigation-systems-2nd-ed-978-1-60807-005-3_compress (2).pdf`
   - *Principles of GNSS, Inertial, and Multisensor Integrated Navigation Systems* (2nd Edition) — Paul D. Groves.
2. **Trang web mô phỏng tương tác (Offline HTML):**
   - [`sim_groves_2_4_2_5.html`](./sim_groves_2_4_2_5.html) — Mô phỏng trực quan toàn bộ **Chương 2 (Mục 2.1 – 2.5.5)**:
     - **2.1:** Hệ quy chiếu (ECI, ECEF, Local Nav NED, Wander-Azimuth, Body) & ký hiệu 3 chỉ số.
     - **2.2:** Tư thế 3D (Euler, DCM, Quaternion, Rotation Vector), Gimbal Lock & tính không giao hoán.
     - **2.3:** Động học trong hệ quy chiếu quay (Coriolis, Ly tâm) & đạo hàm góc Euler.
     - **2.4:** Ellipsoid WGS84, bán kính cong $R_N, R_E$, chuyển đổi LLA ↔ ECEF, Geoid, Trọng lực Somigliana & Specific Force.
     - **2.5:** Biến đổi giữa ECI / ECEF / NED và bài toán cánh tay đòn (Lever Arm).
   - [`sim_groves_ch5_ins.html`](./sim_groves_ch5_ins.html) — Mô phỏng giải thuật **Chương 5: Inertial Navigation (INS)**:
     - **5.1:** Sơ đồ khối kiến trúc 4 bước (ECI / ECEF / NED cơ bản / NED chính xác) & hiệu ứng rò rỉ trọng lực khi nghiêng.
     - **5.6:** Khởi tạo tư thế (Leveling, Direct Gyrocompassing, sai số theo vĩ độ $\sec L_b$, cấp chính xác IMU) & Fine Alignment.
     - **5.3:** Chạy từng bước (`1→4`) và liên tục giải thuật INS hệ **ECEF** (`Nav_equations_ECEF`).
     - **5.4:** Chạy từng bước (`1→4`) và liên tục giải thuật INS hệ **NED** (`Nav_equations_NED`), trực quan hóa Transport Rate $\boldsymbol{\omega}_{en}^n$ và đối chiếu chéo với ECEF.
     - **5.5:** Tối ưu hóa cập nhật tư thế (Bậc 1/2/3 vs Rodrigues) & hiệu ứng Coning/Sculling.
     - **5.7:** Lan truyền sai số INS ngắn hạn ($t, t^2, t^3$), dao động Schuler (~84.4 phút) & mất ổn định kênh độ cao.

3. **Bộ mã nguồn MATLAB triển khai chi tiết ([`matlab_ins/`](./matlab_ins/)):**
   - Tuân thủ tên biến và cấu trúc của Paul D. Groves kèm chú thích tiếng Việt và số công thức trong sách:
     - **Hàm nền tảng (Ch. 2):** `Skew_symmetric.m`, `Radii_of_curvature.m`, `Euler_to_CTM.m`, `CTM_to_Euler.m`, `Gravity_ECEF.m`, `Gravity_NED.m`, `NED_to_ECEF.m`, `ECEF_to_NED.m`.
     - **Mô hình & bù sai số IMU (Ch. 4):** `IMU_model.m` `(4.16)–(4.17)`, `Compensate_IMU_errors.m` `(4.19)–(4.20)`.
     - **Khởi tạo & Covariance EKF (Ch. 3, 5, 14):** `Coarse_alignment_NED.m` `(5.101)–(5.106)`, `Initialize_NED.m`, `Initialize_EKF_P_matrix.m` `(14.92)–(14.95)`.
     - **Giải thuật INS & Đánh giá sai số (Ch. 5):** `Nav_equations_ECEF.m`, `Nav_equations_NED.m`, `Calculate_errors_NED.m`.
     - **Script chạy kiểm chứng:** [`Demo_INS_ECEF_NED_and_EKF_Init.m`](./matlab_ins/Demo_INS_ECEF_NED_and_EKF_Init.m).

## Nguồn tham khảo

- **Mã nguồn MATLAB mẫu (.m) của tác giả (Groves):**
  - <https://github.com/zbai/MATLAB-Groves/tree/master/MATLAB>
  - Chứa các file `.m` minh họa và kiểm chứng công thức trong sách (ví dụ Chương 2: `Euler_to_CTM.m`, `CTM_to_Euler.m`, `NED_to_ECEF.m`, `ECEF_to_NED.m`, `Radii_of_curvature.m`, `Gravity_NED.m`, `ECEF_to_ECI.m`, `ECI_to_ECEF.m`...).
