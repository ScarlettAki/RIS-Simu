% 相位向量
theta = linspace(-pi, pi, 500);  % 从 -π 到 π

% 设定不同 Rn 下的幅度曲线（例如你可以用拟合函数，也可以用原始数据）
v1 = 0.9 + 0.1*cos(theta+0.01*pi);   % 示例函数，仅为演示
v2 = 0.8 + 0.2*cos(theta+0.02*pi);
v3 = 0.7 + 0.3*cos(theta+0.03*pi);
v4 = 0.6 + 0.4*cos(theta+0.04*pi);

% 复平面上的坐标
z1 = v1 .* exp(1j*theta);
z2 = v2 .* exp(1j*theta);
z3 = v3 .* exp(1j*theta);
z4 = v4 .* exp(1j*theta);

% 绘图
figure; hold on; axis equal;
plot(real(z1), imag(z1), '--c', 'LineWidth', 1.5);
plot(real(z2), imag(z2), ':k', 'LineWidth', 1.5);
plot(real(z3), imag(z3), '--r', 'LineWidth', 1.5);
plot(real(z4), imag(z4), '-g', 'LineWidth', 1.5);

% % 单位圆参考线
% t = linspace(0, 2*pi, 300);
% plot(cos(t), sin(t), 'k:', 'LineWidth', 0.8); % unit circle

% legend('R_n = 1.0 \Omega', 'R_n = 1.5 \Omega', ...
%        'R_n = 2.0 \Omega', 'R_n = 2.5 \Omega', 'Unit Circle');
xlabel('Real Part'); ylabel('Imaginary Part');
% title('Reflection Coefficient Trajectories in Complex Plane');
grid on