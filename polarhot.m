% 创建数据
theta = linspace(0, 2*pi, 100);
r = linspace(0, 4, 80);
[Theta, R] = meshgrid(theta, r);

% 数据函数
Z = sin(R) .* cos(3*Theta);

% 转换为直角坐标
X = R .* cos(Theta);
Y = R .* sin(Theta);

% 绘制
figure
pcolor(X, Y, Z);
shading interp  % 平滑着色
axis equal
colorbar
title('极坐标热图 - pcolor方法')