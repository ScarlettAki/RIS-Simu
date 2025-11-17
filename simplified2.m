%%计算每个RIS单元的辐射图
% 角度和方向向量
theta_in=30; % ZOA入射角
theta_out_range = linspace(0, 89, 179); % 散射角
theta_target=50; % ZOD出射角
phi_in=0; % AOA方位角假设为0
phi_out=180; % AOD方位角假设为0
phi_target=180;
% 参数初始化
f=6e9; % 频率6 GHz
lambda=3e8/f; % 波长
omega=2*pi*f; % 角频率
miu=4*pi*1e-7; % 真空磁导率
epsilon=8.854e-12; % 真空介电常数
eta=377;%自由空间波阻抗
k=2*pi/lambda; % 波数
RIS_size=32; % RIS阵列大小 (32x32元件)
d=lambda/2; % RIS单元间距 (半波长)
% 初始化RIS元件的相位调制矩阵
[x,y]=meshgrid(1:RIS_size,1:RIS_size);
dx=(x-1) * d; % 每个元件的x方向位置
dy=(y-1) * d; % 每个元件的y方向位置
dz=zeros(size(dx)); % 假设RIS在平面上

% 定义入射方向向量
r_in = [sind(theta_in) * cosd(phi_in), sind(theta_in) * sind(phi_in), cosd(theta_in)];
r_target = [sind(theta_target) * cosd(phi_target), sind(theta_target) * sind(phi_target), cosd(theta_target)];



f_ris=zeros(1,length(theta_out_range));
Fvv=zeros(1,length(theta_out_range));
Fvh=zeros(1,length(theta_out_range));
Fhv=zeros(1,length(theta_out_range));
Fhh=zeros(1,length(theta_out_range));
Fv=zeros(1,length(theta_out_range));
Fh=zeros(1,length(theta_out_range));
Gain=zeros(1,length(theta_out_range));

%非理想相位调制
for t = 1:length(theta_out_range)
    theta_out = theta_out_range(t);
    r_out = [sind(theta_out) * cosd(phi_out), sind(theta_out) * sind(phi_out), cosd(theta_out)];

    fvv=zeros(RIS_size,RIS_size);
    fhh=zeros(RIS_size,RIS_size);
    fhv=zeros(RIS_size,RIS_size);
    fvh=zeros(RIS_size,RIS_size);

    R_real=zeros(RIS_size,RIS_size);
    R_ideal = zeros(RIS_size,RIS_size);
    for i = 1:RIS_size
        for j = 1:RIS_size

            R_ideal(i,j) = exp(-2j*pi/lambda*(dx(i,j)*(r_in(1)+r_target(1))+dy(i,j)*(r_in(2)+r_target(2))));

            eta_e=eta/cosd(theta_in);%垂直极化波
            R_real(i,j)=((1+R_ideal(i,j))*eta-(1-R_ideal(i,j))*eta_e)/((1+R_ideal(i,j))*eta+(1-R_ideal(i,j))*eta_e);
             fvv(i,j)=1j*((1+R_real(i,j))*cosd(theta_in)-(1-R_real(i,j))*cosd(theta_out))*cosd(phi_out-phi_in)*sinc(sind(phi_out)*sind(theta_out)/2)*sinc(cosd(phi_out)*sind(theta_out)/2)*pi/2;
            fhv(i,j)=-1j*((1+R_real(i,j))*cosd(theta_out)*cosd(theta_in)-(1-R_real(i,j)))*sind(phi_out-phi_in)*sinc(sind(phi_out)*sind(theta_out)/2)*sinc(cosd(phi_out)*sind(theta_out)/2)*pi/2;
           Fvv(t) = Fvv(t)+fvv(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
            Fhv(t) = Fhv(t)+fhv(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));

            eta_e=eta*cosd(theta_in);%水平极化波
            R_real(i,j)=((1+R_ideal(i,j))*eta-(1-R_ideal(i,j))*eta_e)/((1+R_ideal(i,j))*eta+(1-R_ideal(i,j))*eta_e);
           fhh(i,j)=1j*((1+R_real(i,j))*cosd(theta_out)-(1-R_real(i,j))*cosd(theta_in))*cosd(phi_out-phi_in)*sinc(sind(phi_out)*sind(theta_out)/2)*sinc(cosd(phi_out)*sind(theta_out)/2)*pi/2;
            fvh(i,j)=1j*((1+R_real(i,j))-(1-R_real(i,j))*cosd(theta_out)*cosd(theta_in))*sind(phi_out-phi_in)*sinc(sind(phi_out)*sind(theta_out)/2)*sinc(cosd(phi_out)*sind(theta_out)/2)*pi/2;
             Fhh(t) = Fhh(t)+fhh(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
            Fvh(t) = Fvh(t)+fvh(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));

        end
    end

    Gain(t)=abs(Fvh(t)+Fhv(t)+Fvv(t)+Fhh(t));
    Fv(t)=abs(Fvv(t));
    Fh(t)=abs(Fhh(t));
    % Gain(t)=abs(h_vh*Fvh(t)+h_vv*Fvv(t)+h_hv*Fhv(t)+h_hh*Fhh(t));
    % Fv(t)=abs(h_vh*Fvh(t)+h_vv*Fvv(t));
    % Fh(t)=abs(h_hv*Fhv(t)+h_hh*Fhh(t));


end


figure;
plot(theta_out_range, 20 * log10(Gain));
hold on
xlabel('出射角度 \theta_{out} (°)');
ylabel('增益 (dB)');
title('非理想相位调制的辐射方向图');
grid on;

figure;
plot(theta_out_range,20 * log10(Fv));
% hold on
% plot(theta_out_range,20 * log10(Fh));
% legend('vertical','horizontal');
% xlabel('出射角度 \theta_{out} (°)');
% ylabel('增益 (dB)');
% title('不同极化方向的辐射方向图');
% grid on;

%理想相位调制

Fvv=zeros(1,length(theta_out_range));
Fvh=zeros(1,length(theta_out_range));
Fhv=zeros(1,length(theta_out_range));
Fhh=zeros(1,length(theta_out_range));
Fv=zeros(1,length(theta_out_range));
Fh=zeros(1,length(theta_out_range));
Gain=zeros(1,length(theta_out_range));

for t = 1:length(theta_out_range)
    theta_out = theta_out_range(t);
    r_out = [sind(theta_out) * cosd(phi_out), sind(theta_out) * sind(phi_out), cosd(theta_out)];

    fvv=zeros(RIS_size,RIS_size);
    fhh=zeros(RIS_size,RIS_size);
    fhv=zeros(RIS_size,RIS_size);
    fvh=zeros(RIS_size,RIS_size);

    R_real=zeros(RIS_size,RIS_size);
    R_ideal = zeros(RIS_size,RIS_size);

    for i = 1:RIS_size
        for j = 1:RIS_size

            R_ideal(i,j) = exp(-2j*pi/lambda*(dx(i,j)*(r_in(1)+r_target(1))+dy(i,j)*(r_in(2)+r_target(2))));

            fhh(i,j)=1j*((1+R_ideal(i,j))*cosd(theta_out)-(1-R_ideal(i,j))*cosd(theta_in))*cosd(phi_out-phi_in)*sinc(sind(phi_out)*sind(theta_out)/2+sind(phi_in)*sind(theta_in)/2)*sinc(cosd(phi_out)*sind(theta_out)/2+cosd(phi_in)*sind(theta_in)/2)*pi/2;
            fvh(i,j)=1j*((1+R_ideal(i,j))-(1-R_ideal(i,j))*cosd(theta_out)*cosd(theta_in))*sind(phi_out-phi_in)*sinc(sind(phi_out)*sind(theta_out)/2+sind(phi_in)*sind(theta_in)/2)*sinc(cosd(phi_out)*sind(theta_out)/2+cosd(phi_in)*sind(theta_in)/2)*pi/2;
            Fhh(t) = Fhh(t)+fhh(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
            Fvh(t) = Fvh(t)+fvh(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));


            fvv(i,j)=1j*((1+R_ideal(i,j))*cosd(theta_in)-(1-R_ideal(i,j))*cosd(theta_out))*cosd(phi_out-phi_in)*sinc(sind(phi_out)*sind(theta_out)/2+sind(phi_in)*sind(theta_in)/2)*sinc(cosd(phi_out)*sind(theta_out)/2+cosd(phi_in)*sind(theta_in)/2)*pi/2;
            fhv(i,j)=-1j*((1+R_ideal(i,j))*cosd(theta_out)*cosd(theta_in)-(1-R_ideal(i,j)))*sind(phi_out-phi_in)*sinc(sind(phi_out)*sind(theta_out)/2+sind(phi_in)*sind(theta_in)/2)*sinc(cosd(phi_out)*sind(theta_out)/2+cosd(phi_in)*sind(theta_in)/2)*pi/2;
            Fvv(t) = Fvv(t)+fvv(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
            Fhv(t) = Fhv(t)+fhv(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
        end
    end
   % Gain(t)=abs(Fvh(t))+abs(Fhv(t))+abs(Fvv(t))+abs(Fhh(t));
      Gain(t)=abs(h_vh*Fvh(t)+h_hv*Fhv(t)+h_vv*Fvv(t)+h_hh*Fhh(t));
    % % 
    % Fv(t)=abs(Fvv(t)+Fhv(t));
    % Fh(t)=abs(Fhh(t)+Fvh(t));
     %     Fv(t)=abs(h_vv*Fvv(t)+h_vh*Fvh(t));
     % Fh(t)=abs(h_hh*Fhh(t)+h_hv*Fhv(t));
     % Gain(t)=sqrt((Fv(t))^2+(Fv(t))^2);
    % Fv(t)=abs(h_vh*Fvh(t)+h_vv*Fvv(t));
    % Fh(t)=abs(h_hv*Fhv(t)+h_hh*Fhh(t));
end
% 
%figure;
%line_n=plot(theta_out_range, 20*log10(Gain),'DisplayName',['RIS size=',num2str(RIS_size),',\theta_{in}=',num2str(theta_in),',\theta_{target}=',num2str(theta_target)]);
% line_n=plot(theta_out_range, 20*log10(Gain),'DisplayName',['RIS size=',num2str(RIS_size),',\theta_{in}=',num2str(theta_in)]);
% line_n=plot(theta_out_range, 20*log10(Gain),'DisplayName','d=\lambda/2');
hold on
grid on
xlabel('出射角度 \theta_{out} (°)');
ylabel('增益 (dB)');
title('理想相位调制的辐射方向图');
lines=findobj(gca,'Type','line');
lines=flipud(lines);
legend(lines,{lines.DisplayName});

% figure;
% plot(theta_out_range,20 * log10(Fv));
% hold on
% plot(theta_out_range,20 * log10(Fh));
% legend('Ideal vertical','Ideal horizontal');
% xlabel('出射角度 \theta_{out} (°)');
% ylabel('增益 (dB)');
% title('不同极化方向的辐射方向图');
% grid on;

% 
% %改进的相位调制
% 
% Fvv=zeros(1,length(theta_out_range));
% Fvh=zeros(1,length(theta_out_range));
% Fhv=zeros(1,length(theta_out_range));
% Fhh=zeros(1,length(theta_out_range));
% Fv=zeros(1,length(theta_out_range));
% Fh=zeros(1,length(theta_out_range));
% Gain=zeros(1,length(theta_out_range));
% 
% for t = 1:length(theta_out_range)
%     theta_out = theta_out_range(t);
%     r_out = [sind(theta_out) * cosd(phi_out), sind(theta_out) * sind(phi_out), cosd(theta_out)];
% 
%     fvv=zeros(RIS_size,RIS_size);
%     fhh=zeros(RIS_size,RIS_size);
%     fhv=zeros(RIS_size,RIS_size);
%     fvh=zeros(RIS_size,RIS_size);
% 
%     R_real=zeros(RIS_size,RIS_size);
%     R_ideal = zeros(RIS_size,RIS_size);
%     theta_xy= zeros(RIS_size,RIS_size);
%     for i = 1:RIS_size
%         for j = 1:RIS_size
% 
%             % R_ideal(i,j) = exp(1j*phi-2j*pi/lambda*(dx(i,j)*(r_in(1)+r_target(1))+dy(i,j)*(r_in(2)+r_target(2))))*exp(1j*asin((1-cosd(theta_in)*cosd(theta_out))/(cosd(theta_in)+cosd(theta_out)*tand(phi_out-phi_in))*sin(phi-2*pi/lambda*(dx(i,j)*(r_in(1)+r_target(1))+dy(i,j)*(r_in(2)+r_target(2))))));
%             % R_ideal(i,j) = exp(1j*phi-2j*pi/lambda*(dx(i,j)*(r_in(1)+r_target(1))+dy(i,j)*(r_in(2)+r_target(2))))*exp(1j*asin(func(phi_target-phi_in+1,theta_target*2+1)*sind(phi-2*pi/lambda*(dx(i,j)*(r_in(1)+r_target(1))+dy(i,j)*(r_in(2)+r_target(2))))));
% %            cor=exp(1j*asin(func(phi_target-phi_in+1,theta_target*2+1)*sind(phi-360/lambda*(dx(i,j)*(r_in(1)+r_target(1))+dy(i,j)*(r_in(2)+r_target(2))))));
%             R_ideal(i,j) = exp(1j*phi/180*pi-2j*pi/lambda*(dx(i,j)*(r_in(1)+r_target(1))+dy(i,j)*(r_in(2)+r_target(2))))*cor/abs(cor);
%             R_ideal(i,j) = exp(1j*phi/180*pi-2j*pi/lambda*(dx(i,j)*(r_in(1)+r_target(1))+dy(i,j)*(r_in(2)+r_target(2))));
%             [theta_xy(i,j)] = count_theta_xy(theta_in,theta_out,phi_out-phi_in,phi/180*pi-2*pi/lambda*(dx(i,j)*(r_in(1)+r_target(1))+dy(i,j)*(r_in(2)+r_target(2))),h_vv,h_vh,h_hv,h_hh);
%             R_ideal(i,j) = exp(1j*theta_xy(i,j));
%             fhh(i,j)=1j*((1+R_ideal(i,j))*cosd(theta_out)-(1-R_ideal(i,j))*cosd(theta_in))*cosd(phi_out-phi_in)*sinc(sind(phi_out)*sind(theta_out)/2)*sinc(cosd(phi_out)*sind(theta_out)/2)*pi/2;
%             fvh(i,j)=1j*((1+R_ideal(i,j))-(1-R_ideal(i,j))*cosd(theta_out)*cosd(theta_in))*sind(phi_out-phi_in)*sinc(sind(phi_out)*sind(theta_out)/2)*sinc(cosd(phi_out)*sind(theta_out)/2)*pi/2;
%             Fhh(t) = Fhh(t)+fhh(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
%             Fvh(t) = Fvh(t)+fvh(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
% 
% 
%             fvv(i,j)=1j*((1+R_ideal(i,j))*cosd(theta_in)-(1-R_ideal(i,j))*cosd(theta_out))*cosd(phi_out-phi_in)*sinc(sind(phi_out)*sind(theta_out)/2)*sinc(cosd(phi_out)*sind(theta_out)/2)*pi/2;
%             fhv(i,j)=-1j*((1+R_ideal(i,j))*cosd(theta_out)*cosd(theta_in)-(1-R_ideal(i,j)))*sind(phi_out-phi_in)*sinc(sind(phi_out)*sind(theta_out)/2)*sinc(cosd(phi_out)*sind(theta_out)/2)*pi/2;
%             Fvv(t) = Fvv(t)+fvv(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
%             Fhv(t) = Fhv(t)+fhv(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
%         end
%     end
%    % Gain(t)=abs(Fvh(t))+abs(Fhv(t))+abs(Fvv(t))+abs(Fhh(t));
%     Gain(t)=abs(h_vh*Fvh(t)+h_hv*Fhv(t)+h_vv*Fvv(t)+h_hh*Fhh(t));
% 
%     Fv(t)=abs(Fvv(t)+Fhv(t));
%     Fh(t)=abs(Fhh(t)+Fvh(t));
% 
% end
% 
% 
% 
% 
% % figure;
% plot(theta_out_range, 20 * log10(Gain));
% legend('Ideal gain','Improved gain');
% hold on
% xlabel('出射角度 \theta_{out} (°)');
% ylabel('增益 (dB)');
% title('理想相位调制的辐射方向图');
% grid on;

% figure;
% plot(theta_out_range,20 * log10(Fv));
% hold on
% plot(theta_out_range,20 * log10(Fh));
% legend('Ideal vertical','Ideal horizontal');
% xlabel('出射角度 \theta_{out} (°)');
% ylabel('增益 (dB)');
% title('不同极化方向的辐射方向图');
% grid on;

% 


% 
% % f_ris1=zeros(1,length(theta_out_range));
% % f_ris2=zeros(1,length(theta_out_range));
% % f_ris3=zeros(1,length(theta_out_range));
% % for t = 1:length(theta_out_range)
% %     theta_out = theta_out_range(t);
% %     theta_in=theta_out;                                  
% %     r_out = [sind(theta_out) * cosd(phi_out), sind(theta_out) * sind(phi_out), cosd(theta_out)];
% %
% %     fvv=zeros(RIS_size,RIS_size);
% %     fhh=zeros(RIS_size,RIS_size);
% %
% %     R_real=zeros(RIS_size,RIS_size);
% %     R_ideal = zeros(RIS_size,RIS_size);
% %
% %     for i = 1:RIS_size
% %         for j = 1:RIS_size
% %
% %             R_ideal(i,j) = exp(-2j*pi/lambda*(dx(i,j)*(r_in(1)+r_target(1))+dy(i,j)*(r_in(2)+r_target(2))));
% %
% %             eta_e=eta/cosd(theta_in);
% %             R_real(i,j)=((1+R_ideal(i,j))*eta-(1-R_ideal(i,j))*eta_e)/((1+R_ideal(i,j))*eta+(1-R_ideal(i,j))*eta_e);
% %             fvv(i,j)=1j*(-(1+R_real(i,j))*cosd(theta_in)+(1-R_real(i,j))*cosd(theta_out))*sinc(sind(theta_out)/2)*pi/2;
% %             Fvv(t) = Fvv(t)+fvv(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
% %
% %             eta_e=eta*cosd(theta_in);
% %             R_real(i,j)=((1+R_ideal(i,j))*eta-(1-R_ideal(i,j))*eta_e)/((1+R_ideal(i,j))*eta+(1-R_ideal(i,j))*eta_e);
% %             fhh(i,j)=-1j*(-(1+R_real(i,j))*cosd(theta_out)+(1-R_real(i,j))*cosd(theta_in))*sinc(sind(theta_out)/2)*pi/2;
% %             Fhh(t) = Fhh(t)+fhh(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
% %
% %         end
% %     end
% %     Gain(t)=sqrt((imag(Fhh(t)))^2+(real(Fhh(t)))^2+(real(Fvv(t)))^2+(imag(Fvv(t)))^2);
% %     f_ris(t)=sqrt(abs(fhh(16,16))^2+abs(fvv(1,16))^2);
% %   f_ris1(t)=sqrt(abs(fhh(16,16))^2+abs(fvv(16,16))^2);
% %    f_ris2(t)=sqrt(abs(fhh(16,15))^2+abs(fvv(16,15))^2);
% %    f_ris3(t)=sqrt(abs(fhh(16,14))^2+abs(fvv(16,14))^2);
% %     Fv(t)=abs(Fvv(t));
% %     Fh(t)=abs(Fhh(t));
% %
% % end
% %
% figure;
% plot(theta_out_range,f_ris1);
% hold on
% plot(theta_out_range,f_ris2);
% plot(theta_out_range,f_ris3);
% % plot(theta_out_range, (cosd(theta_out_range).^2));
% % plot(theta_out_range, (cosd(theta_out_range).^2).^0.5);
% % plot(theta_out_range, (cosd(theta_out_range).^2).^2);
% % legend('f_ris','cos\theta','cos^0.5\theta','cos^2\theta');
% xlabel('出射角度 \theta_{out} (°)');
% ylabel('增益 (dB)');
% title('辐射方向图');
% grid on;
% 




% 
% Fvv=zeros(1,length(theta_out_range));
% Fvh=zeros(1,length(theta_out_range));
% Fhv=zeros(1,length(theta_out_range));
% Fhh=zeros(1,length(theta_out_range));
% Fv=zeros(1,length(theta_out_range));
% Fh=zeros(1,length(theta_out_range));
% Gain=zeros(1,length(theta_out_range));
% 
% for t = 1:length(theta_out_range)
%     theta_out = theta_out_range(t);
%     r_out = [sind(theta_out) * cosd(phi_out), sind(theta_out) * sind(phi_out), cosd(theta_out)];
% 
%     fvv=zeros(RIS_size,RIS_size);
%     fhh=zeros(RIS_size,RIS_size);
%     fhv=zeros(RIS_size,RIS_size);
%     fvh=zeros(RIS_size,RIS_size);
% 
%     R_real=zeros(RIS_size,RIS_size);
%     R_ideal = zeros(RIS_size,RIS_size);
% 
%     for i = 1:RIS_size
%         for j = 1:RIS_size
% 
%             R_ideal(i,j) = exp(-2j*pi/lambda*(dx(i,j)*(r_in(1)+r_target(1))+dy(i,j)*(r_in(2)+r_target(2))));
% 
%             fhh(i,j)=1j*((1+R_ideal(i,j))*cosd(theta_out)-(1-R_ideal(i,j))*cosd(theta_in))*cosd(phi_out-phi_in)*sinc(sind(phi_out)*sind(theta_out)/2)*sinc(cosd(phi_out)*sind(theta_out)/2)*pi/2;
%             fvh(i,j)=1j*((1+R_ideal(i,j))-(1-R_ideal(i,j))*cosd(theta_out)*cosd(theta_in))*sind(phi_out-phi_in)*sinc(sind(phi_out)*sind(theta_out)/2)*sinc(cosd(phi_out)*sind(theta_out)/2)*pi/2;
%             Fhh(t) = Fhh(t)+fhh(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
%             Fvh(t) = Fvh(t)+fvh(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
% 
% 
%             fvv(i,j)=1j*((1+R_ideal(i,j))*cosd(theta_in)-(1-R_ideal(i,j))*cosd(theta_out))*cosd(phi_out-phi_in)*sinc(sind(phi_out)*sind(theta_out)/2)*sinc(cosd(phi_out)*sind(theta_out)/2)*pi/2;
%             fhv(i,j)=-1j*((1+R_ideal(i,j))*cosd(theta_out)*cosd(theta_in)-(1-R_ideal(i,j)))*sind(phi_out-phi_in)*sinc(sind(phi_out)*sind(theta_out)/2)*sinc(cosd(phi_out)*sind(theta_out)/2)*pi/2;
%             Fvv(t) = Fvv(t)+fvv(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
%             Fhv(t) = Fhv(t)+fhv(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
%         end
%     end
%     Gain(t)=abs(h_vh*Fvh(t)+h_hv*Fhv(t)+h_vv*Fvv(t)+h_hh*Fhh(t));
% 
%     Fv(t)=abs(Fvv(t)+Fhv(t));
%     Fh(t)=abs(Fhh(t)+Fvh(t));
% 
% end
% % 
% % figure;
% plot(theta_out_range, 20*log10(Gain));



% Fvv=zeros(1,length(theta_out_range));
% Fvh=zeros(1,length(theta_out_range));
% Fhv=zeros(1,length(theta_out_range));
% Fhh=zeros(1,length(theta_out_range));
% Fv=zeros(1,length(theta_out_range));
% Fh=zeros(1,length(theta_out_range));
% Gain=zeros(1,length(theta_out_range));
% 
% for t = 1:181
% 
%     theta_target = theta_out_range(t);
%     theta_out=theta_target;
%     r_out = [sind(theta_out) * cosd(phi_out), sind(theta_out) * sind(phi_out), cosd(theta_out)];
%     r_target = [sind(theta_target) * cosd(phi_target), sind(theta_target) * sind(phi_target), cosd(theta_target)];
%     fvv=zeros(RIS_size,RIS_size);
%     fhh=zeros(RIS_size,RIS_size);
%     fhv=zeros(RIS_size,RIS_size);
%     fvh=zeros(RIS_size,RIS_size);
% 
%     R_real=zeros(RIS_size,RIS_size);
%     R_ideal = zeros(RIS_size,RIS_size);
% 
%     for i = 1:RIS_size
%         for j = 1:RIS_size
% 
%             R_ideal(i,j) = exp(1j*theta_target/180*pi);
% 
%             fhh(i,j)=1j*((1+R_ideal(i,j))*cosd(theta_out)-(1-R_ideal(i,j))*cosd(theta_in))*cosd(phi_out-phi_in)*sinc(sind(phi_out)*sind(theta_out)/2+sind(phi_in)*sind(theta_in)/2)*sinc(cosd(phi_out)*sind(theta_out)/2+cosd(phi_in)*sind(theta_in)/2)*pi/2;
%             fvh(i,j)=1j*((1+R_ideal(i,j))-(1-R_ideal(i,j))*cosd(theta_out)*cosd(theta_in))*sind(phi_out-phi_in)*sinc(sind(phi_out)*sind(theta_out)/2+sind(phi_in)*sind(theta_in)/2)*sinc(cosd(phi_out)*sind(theta_out)/2+cosd(phi_in)*sind(theta_in)/2)*pi/2;
%             Fhh(t) = Fhh(t)+fhh(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
%             Fvh(t) = Fvh(t)+fvh(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
% 
% 
%             fvv(i,j)=1j*((1+R_ideal(i,j))*cosd(theta_in)-(1-R_ideal(i,j))*cosd(theta_out))*cosd(phi_out-phi_in)*sinc(sind(phi_out)*sind(theta_out)/2+sind(phi_in)*sind(theta_in)/2)*sinc(cosd(phi_out)*sind(theta_out)/2+cosd(phi_in)*sind(theta_in)/2)*pi/2;
%             fhv(i,j)=-1j*((1+R_ideal(i,j))*cosd(theta_out)*cosd(theta_in)-(1-R_ideal(i,j)))*sind(phi_out-phi_in)*sinc(sind(phi_out)*sind(theta_out)/2+sind(phi_in)*sind(theta_in)/2)*sinc(cosd(phi_out)*sind(theta_out)/2+cosd(phi_in)*sind(theta_in)/2)*pi/2;
%             Fvv(t) = Fvv(t)+fvv(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
%             Fhv(t) = Fhv(t)+fhv(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
%         end
%     end
%     Gain(t)=abs(Fvh(t)+Fhv(t)+Fvv(t)+Fhh(t));
% 
%     Fv(t)=abs(Fvv(t)+Fhv(t));
%     Fh(t)=abs(Fhh(t)+Fvh(t));
% 
% end
% % 
% 
% plot(theta_out_range, abs(Fvv));
% grid on
% hold on

% 
% Fvv=zeros(1,length(theta_out_range));
% Fvh=zeros(1,length(theta_out_range));
% Fhv=zeros(1,length(theta_out_range));
% Fhh=zeros(1,length(theta_out_range));
% Fv=zeros(1,length(theta_out_range));
% Fh=zeros(1,length(theta_out_range));
% Gain=zeros(1,length(theta_out_range));
% 
% for t = 1:length(theta_out_range)
%     theta_out = theta_out_range(t);
% theta_in=theta_out;
% theta_target=theta_out;
%     r_out = [sind(theta_out) * cosd(phi_out), sind(theta_out) * sind(phi_out), cosd(theta_out)];
% r_in = [sind(theta_in) * cosd(phi_in), sind(theta_in) * sind(phi_in), cosd(theta_in)];
% r_target = [sind(theta_target) * cosd(phi_target), sind(theta_target) * sind(phi_target), cosd(theta_target)];
%     fvv=zeros(RIS_size,RIS_size);
%     fhh=zeros(RIS_size,RIS_size);
%     fhv=zeros(RIS_size,RIS_size);
%     fvh=zeros(RIS_size,RIS_size);
% 
%     R_real=zeros(RIS_size,RIS_size);
%     R_ideal = zeros(RIS_size,RIS_size);
% 
%     for i = 1:RIS_size
%         for j = 1:RIS_size
% 
%             R_ideal(i,j) = exp(-2j*pi/lambda*(dx(i,j)*(r_in(1)+r_target(1))+dy(i,j)*(r_in(2)+r_target(2))));
% 
%             fhh(i,j)=1j*((1+R_ideal(i,j))*cosd(theta_out)-(1-R_ideal(i,j))*cosd(theta_in))*cosd(phi_out-phi_in)*sinc(sind(phi_out)*sind(theta_out)/2+sind(phi_in)*sind(theta_in)/2)*sinc(cosd(phi_out)*sind(theta_out)/2+cosd(phi_in)*sind(theta_in)/2)*pi/2;
%             fvh(i,j)=1j*((1+R_ideal(i,j))-(1-R_ideal(i,j))*cosd(theta_out)*cosd(theta_in))*sind(phi_out-phi_in)*sinc(sind(phi_out)*sind(theta_out)/2+sind(phi_in)*sind(theta_in)/2)*sinc(cosd(phi_out)*sind(theta_out)/2+cosd(phi_in)*sind(theta_in)/2)*pi/2;
%             Fhh(t) = Fhh(t)+fhh(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
%             Fvh(t) = Fvh(t)+fvh(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
% 
% 
%             fvv(i,j)=1j*((1+R_ideal(i,j))*cosd(theta_in)-(1-R_ideal(i,j))*cosd(theta_out))*cosd(phi_out-phi_in)*sinc(sind(phi_out)*sind(theta_out)/2+sind(phi_in)*sind(theta_in)/2)*sinc(cosd(phi_out)*sind(theta_out)/2+cosd(phi_in)*sind(theta_in)/2)*pi/2;
%             fhv(i,j)=-1j*((1+R_ideal(i,j))*cosd(theta_out)*cosd(theta_in)-(1-R_ideal(i,j)))*sind(phi_out-phi_in)*sinc(sind(phi_out)*sind(theta_out)/2+sind(phi_in)*sind(theta_in)/2)*sinc(cosd(phi_out)*sind(theta_out)/2+cosd(phi_in)*sind(theta_in)/2)*pi/2;
%             Fvv(t) = Fvv(t)+fvv(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
%             Fhv(t) = Fhv(t)+fhv(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
%         end
%     end
%    Gain(t)=abs(Fvh(t))+abs(Fhv(t))+abs(Fvv(t))+abs(Fhh(t));
%     % Gain(t)=abs(h_vh*Fvh(t)+h_hv*Fhv(t)+h_vv*Fvv(t)+h_hh*Fhh(t));
%     % 
%     Fv(t)=abs(Fvv(t)+Fhv(t));
%     Fh(t)=abs(Fhh(t)+Fvh(t));
%     % Fv(t)=abs(h_vh*Fvh(t)+h_vv*Fvv(t));
%     % Fh(t)=abs(h_hv*Fhv(t)+h_hh*Fhh(t));
% end
% % 
% figure;
% plot(theta_out_range, 20*log10(abs(Fvv)/pi));
% hold on
% grid on
% legend(['RIS size=',num2str(RIS_size),',\theta_{in}=',num2str(theta_in)]);
% xlabel('出射角度 \theta_{out} (°)');
% ylabel('增益 (dB)');
% title('理想相位调制的辐射方向图');
% 
% 
