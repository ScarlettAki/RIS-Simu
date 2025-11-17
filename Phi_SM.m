theta_in=30; % ZOA入射角
theta_target=50; 
theta_out = theta_target;% ZOD出射角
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
% d=lambda/2; % RIS单元间距 (半波长)
d_ris=lambda/2; % RIS单元边长 
d=lambda/2; %RIS单元间距
% 初始化RIS元件的相位矩阵
[x,y]=meshgrid(1:RIS_size,1:RIS_size);
dx=(x-1) * d; % 每个元件的x方向位置
dy=(y-1) * d; % 每个元件的y方向位置
dz=zeros(size(dx)); % 假设RIS在平面上

% 定义入射方向向量
r_in = [sind(theta_in) * cosd(phi_in), sind(theta_in) * sind(phi_in), cosd(theta_in)];
r_target = [sind(theta_target) * cosd(phi_target), sind(theta_target) * sind(phi_target), cosd(theta_target)];

%phi的影响
phi_range = linspace(0, 360, 181); %

Fvv=zeros(1,length(phi_range));

Gain_pa=zeros(1,length(phi_range));
Gain_t=zeros(1,length(phi_range));

for t = 1:length(phi_range)
    
    r_out = [sind(theta_out) * cosd(phi_out), sind(theta_out) * sind(phi_out), cosd(theta_out)];
    fvv=zeros(RIS_size,RIS_size);
    phi=phi_range(t)/180*pi;
    R_real=zeros(RIS_size,RIS_size);
    R_ideal = zeros(RIS_size,RIS_size);
    A=(cosd(theta_out)+cosd(theta_in))*cosd(phi_out-phi_in);
    B=(cosd(theta_in)-cosd(theta_out))*cosd(phi_out-phi_in);
    for i = 1:RIS_size
        for j = 1:RIS_size
            theta_xy=phi-angle(h_vv)-2*pi/lambda*(dx(i,j)*(r_in(1)+r_target(1))+dy(i,j)*(r_in(2)+r_target(2)))-pi/2+asin(B/A*sin(phi-angle(h_vv)-2*pi/lambda*(dx(i,j)*(r_in(1)+r_target(1))+dy(i,j)*(r_in(2)+r_target(2)))-pi/2));
            R_ideal(i,j) = exp(1j*theta_xy);
           
            fvv(i,j)=1j*((1+R_ideal(i,j))*cosd(theta_in)-(1-R_ideal(i,j))*cosd(theta_out))*cosd(phi_out-phi_in)*sinc((sind(phi_out)*sind(theta_out)+sind(phi_in)*sind(theta_in))*d_ris/lambda)*sinc((cosd(phi_out)*sind(theta_out)+cosd(phi_in)*sind(theta_in))*d_ris/lambda)*pi*2*d_ris*d_ris/lambda/lambda;
            Fvv(t) = Fvv(t)+fvv(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
            Gain_t(t)=Gain_t(t)+sinc((sind(phi_out)*sind(theta_out)+sind(phi_in)*sind(theta_in))*d_ris/lambda)*sinc((cosd(phi_out)*sind(theta_out)+cosd(phi_in)*sind(theta_in))*d_ris/lambda)*pi*2*d_ris*d_ris/lambda/lambda*abs(h_vv)*sqrt(A^2+B^2+2*A*B*cos(theta_xy));
        end
    end
    Gain_pa(t)=abs(h_vv*Fvv(t));
end

f_ris=zeros(1,length(phi_range));
Fvv=zeros(1,length(phi_range));
Fvh=zeros(1,length(phi_range));
Fhv=zeros(1,length(phi_range));
Fhh=zeros(1,length(phi_range));
Fv=zeros(1,length(phi_range));
Fh=zeros(1,length(phi_range));
Gain_gm=zeros(1,length(phi_range));

for t = 1:length(phi_range)
    theta_out = theta_target;
    r_out = [sind(theta_out) * cosd(phi_out), sind(theta_out) * sind(phi_out), cosd(theta_out)];
    fvv=zeros(RIS_size,RIS_size);
    fhh=zeros(RIS_size,RIS_size);
    fhv=zeros(RIS_size,RIS_size);
    fvh=zeros(RIS_size,RIS_size);
    checkphi=zeros(RIS_size,RIS_size);
    phi=phi_range(t)/180*pi;
    R_real=zeros(RIS_size,RIS_size);
    R_ideal = zeros(RIS_size,RIS_size);
    A=(cosd(theta_out)+cosd(theta_in))*cosd(phi_out-phi_in);
    B=(cosd(theta_in)-cosd(theta_out))*cosd(phi_out-phi_in);
    for i = 1:RIS_size
        for j = 1:RIS_size
            theta_xy=phi-angle(h_vv)-2*pi/lambda*(dx(i,j)*(r_in(1)+r_target(1))+dy(i,j)*(r_in(2)+r_target(2)))-pi/2;
            R_ideal(i,j) = exp(1j*theta_xy);
           
            fhh(i,j)=1j*((1+R_ideal(i,j))*cosd(theta_out)-(1-R_ideal(i,j))*cosd(theta_in))*cosd(phi_out-phi_in)*sinc((sind(phi_out)*sind(theta_out)+sind(phi_in)*sind(theta_in))*d_ris/lambda)*sinc((cosd(phi_out)*sind(theta_out)+cosd(phi_in)*sind(theta_in))*d_ris/lambda)*pi*2*d_ris*d_ris/lambda/lambda;
            fvh(i,j)=1j*((1+R_ideal(i,j))-(1-R_ideal(i,j))*cosd(theta_out)*cosd(theta_in))*sind(phi_out-phi_in)*sinc((sind(phi_out)*sind(theta_out)+sind(phi_in)*sind(theta_in))*d_ris/lambda)*sinc((cosd(phi_out)*sind(theta_out)+cosd(phi_in)*sind(theta_in))*d_ris/lambda)*pi*2*d_ris*d_ris/lambda/lambda;
            Fhh(t) = Fhh(t)+fhh(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
            Fvh(t) = Fvh(t)+fvh(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));


            fvv(i,j)=1j*((1+R_ideal(i,j))*cosd(theta_in)-(1-R_ideal(i,j))*cosd(theta_out))*cosd(phi_out-phi_in)*sinc((sind(phi_out)*sind(theta_out)+sind(phi_in)*sind(theta_in))*d_ris/lambda)*sinc((cosd(phi_out)*sind(theta_out)+cosd(phi_in)*sind(theta_in))*d_ris/lambda)*pi*2*d_ris*d_ris/lambda/lambda;
            fhv(i,j)=-1j*((1+R_ideal(i,j))*cosd(theta_out)*cosd(theta_in)-(1-R_ideal(i,j)))*sind(phi_out-phi_in)*sinc((sind(phi_out)*sind(theta_out)+sind(phi_in)*sind(theta_in))*d_ris/lambda)*sinc((cosd(phi_out)*sind(theta_out)+cosd(phi_in)*sind(theta_in))*d_ris/lambda)*pi*2*d_ris*d_ris/lambda/lambda;
            Fvv(t) = Fvv(t)+fvv(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
            Fhv(t) = Fhv(t)+fhv(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
            % checkphi(i,j)=theta_xy;
        end
    end
    Gain_gm(t)=abs(h_vv*Fvv(t));
end

figure

hold on
grid on

plot(phi_range,20*log10(Gain_pa));
plot(phi_range,20*log10(Gain_t));
plot(phi_range,20*log10(Gain_gm));
ylabel('Gain(dB)');
xlabel('\Phi (°)')

sigpath=0;
delpath=zeros(RIS_size,RIS_size);
for i = 1:RIS_size
    for j = 1:RIS_size
        delpath(i,j)=2*pi/lambda*(dx(i,j)*(r_in(1)+r_target(1))+dy(i,j)*(r_in(2)+r_target(2)));
        sigpath=sigpath+exp(1j*2*pi/lambda*(dx(i,j)*(r_in(1)+r_target(1))+dy(i,j)*(r_in(2)+r_target(2))));
    end
end

phi_max=mod((angle(h_vv)+angle(sigpath))*180/pi+90,360);
phi_min=mod((angle(h_vv)+angle(sigpath))*180/pi+90+180,360);
xline(phi_max,'--r','HandleVisibility','off');
xline(phi_min,'--b','HandleVisibility','off');

hmax_gm=abs(sinc((sind(phi_out)*sind(theta_out)+sind(phi_in)*sind(theta_in))*d_ris/lambda)*sinc((cosd(phi_out)*sind(theta_out)+cosd(phi_in)*sind(theta_in))*d_ris/lambda)*pi*2*d_ris*d_ris/lambda/lambda*abs(h_vv)*(B*abs(sigpath)+RIS_size*RIS_size*A));
yline(20*log10(hmax_gm),'-.m','DisplayName','GM Max');

% 
[pks_max, locs_max] = findpeaks(Gain_pa);
[pks_min, locs_min] = findpeaks(-Gain_pa);
pks_min=-pks_min;
% xline((locs_max-1)*2,'--r','HandleVisibility','off');
% yline(20*log10(pks_max),'-.r','DisplayName','GM Max');
% xline((locs_min-1)*2-1,'--r','HandleVisibility','off');
% yline(20*log10(pks_min),'-.m','DisplayName','GM Max');
% xline(mod((angle(h_vv)+angle(sigpath))*180/pi+90,360),'--b','HandleVisibility','off');

