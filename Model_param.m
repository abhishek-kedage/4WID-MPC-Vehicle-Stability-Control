clear;
clc;
C1=2*1.6*1e3*180/pi; % N/rad, per axle
C2=2*.5*1e3*180/pi;% N/rad, per axle
Cmz1=2*0.13*1e3*180/pi; % Nm/rad, per axle
Cmz2=2*0.06*1e3*180/pi; % Nm/rad, per axle
Fz=6780;% N, front axle load, for use in ground steering torque Mk
m=1550;% kg, total vehicle m
Jz=2000; % Kg.m^2
L=2.660; %m, wheel base
H=0.1450;% height, m
a=1.064;% m,front axle distance
b=L-a;%m, rear axle distance
hG=0.570;%m, c.g height
tr=0.1490;% track front, m
fo=0.013; %[-] rolling resist. coeff.
f1=6.5e-6; %
%vehicle speed— Use values given in problem
g=9.81;
Kus=(m*g/L)*(b/C1-a/C2)*180/pi; %deg/g
Fzo = m*g/4;
C_d = 0.36;
Area = 2.06;
rho = 1.225;
Upper_level_fuzzy = readfis('Upper_level_fuzzy.fis');

% Steering System Data
Jh=.5; %kg/m^2, handwheel equivalent inertia about KPA
Ch=50; %kg/m^2, damping
Js=20; %kg/m^2, steering wheel equivalent inertia about KPA
Cs=150; %Nm.s/rad, equivalent damping
Ks=1*1e3; % Nm/rad; % Nm/rad; steering system stiffness: CHANGED FROm 10kN
lambda=10*pi/180; %deg>rad, Kingpin inclination angle, front view
nu=3*pi/180; %deg>rad, caster angle, side view;
d= 5e-3;% m, scrub
%N=20;% steering ratio, for conversion to actual hand ; CHANGED
%torque or angle. Do not use.
rl=287e-3;%m, loaded tire radius

speed = [80 120];
eigen_value = zeros(6,2);
for i = 1:length(speed)
    V = speed(i)/3.6;
    Yb=-(C1+C2); % ignoring lateral aerodynamics
    Yr=-(1/V)*(a*C1-b*C2);
    Yd=C1; %ignoring direct effect of Fxt1.
    Nb =-a*C1+b*C2+Cmz1+Cmz2+hG*(fo+f1*V^2)*(C1+C2);
    Nr=(1/V)*(-a^2*C1-b^2*C2+a*Cmz1-b*Cmz2+hG*(fo+f1*V^2)*(C1*a-C2*b));
    Nd= C1*a-Cmz1-hG*(fo+f1*V^2)*C1;

    % Coefficients for (total) ground restoring moment (Mk) about KPA
    Mb=-C1*rl*tan(nu)+Cmz1*cos(sqrt(nu^2+lambda^2));
    Mr=Mb*a/V;
    Md=-Mb-Fz*d*sin(lambda);

    %driver data
    tau=0.2; % driver lag time constant, use value given in problem.
    Kd=100;% Nm/rad, driver gain (starting value, need to tune this as desired)

    % State Space Model Vehicle and Steering
    A = [Yb/(m*V) (Yr/(m*V))-1 0 0 0 Yd/(m*V);
        Nb/Jz Nr/Jz 0 0 0 Nd/Jz;
        0 0 -Ch/Jh -Ks/Jh 0 Ks/Jh;
        0 0 1 0 0 0;
        Mb/Js Mr/Js 0 Ks/Js -Cs/Js (Md-Ks)/Js;
        0 0 0 0 1 0];
    B = [1 0 0;
        0 1 0;
        0 0 1;
        0 0 0;
        0 0 0;
        0 0 0];

    vehicle_ss = ss(A, B, eye(size(A)), 0);
    eigen_value(:,i) = eig(A);
end

% Model Data for Vehicle Dynamics Plus Steering System, HWK 3;
%
C1=2*1.6*1e3*180/pi; % N/rad, per axle
C2=2*.5*1e3*180/pi;% N/rad, per axle
Cmz1=2*0.13*1e3*180/pi; % Nm/rad, per axle
Cmz2=2*0.06*1e3*180/pi; % Nm/rad, per axle
Fz=6780;% N, front axle load, for use in ground steering torque Mk

m=1550;% kg, total vehicle m
Jz=2000; % Kg.m^2
L=2.660; %m, wheel base
H=0.1450;% height, m
a=1.064;% m,front axle distance
b=L-a;%m, rear axle distance
hG=0.570;%m, c.g height
%t1=0.1490;% track front, m
%t2=0.1482; % track rear, m
fo=0.013; %[-] rolling resist. coeff.
f1=6.5e-6; %

%vehicle speed— Use values given in problem
V=100/3.6; %km/hr>m/s or 110 km/hr.
g=9.81
Kus=(m*g/L)*(b/C1-a/C2)*180/pi %deg/g


%%
% Steering System Data
Jh=.5; %kg/m^2, handwheel equivalent inertia about KPA
Ch=50 %kg/m^2, damping
Js=20; %kg/m^2, steering wheel equivalent inertia about KPA
Cs=150; %Nm.s/rad, equivalent damping
Ks=1*1e3; % Nm/rad; % Nm/rad; steering system stiffness: CHANGED FROm 10kN
lambda=10*pi/180; %deg>rad, Kingpin inclination angle, front view
nu=3*pi/180; %deg>rad, caster angle, side view;
d= 5e-3;% m, scrub
N=20;% steering ratio, for conversion to actual hand ; CHANGED
%torque or angle. Do not use.
rl=287e-3;%m, loaded tire radius

%Ignore Tire Transient Effects, i.e, ignore these factors!!
%B_d=0%-.03/V;% s, coefficient of derivative of slip angle, tire relaxation effects (-sigma/V),
%B_prime=0%-0.002/V;% same here

%%
%Derivatives of stability
Yb=-(C1+C2); % ignoring lateral aerodynamics
Yr=-(1/V)*(a*C1-b*C2);
Yd=C1; %ignoring direct effect of Fxt1.

Nb =-a*C1+b*C2+Cmz1+Cmz2+hG*(fo+f1*V^2)*(C1+C2);
Nr=(1/V)*(-a^2*C1-b^2*C2+a*Cmz1-b*Cmz2+hG*(fo+f1*V^2)*(C1*a-C2*b));
Nd= C1*a-Cmz1-hG*(fo+f1*V^2)*C1;

% Ignoring tire transients
% Yb_d=-B_d*Yb;%assuming same tire B_d
% Yr_d=-B_d*Yr;
% Yd_d=-B_d*Yd;
% Nb_d=a*C1*B_d-b*C2*B_d-(Cmz1+Cmz2)*B_prime-hG*(fo+f1*V^2)*(C1+C2)*B_d;
% Nr_d=(1/V)*(a^2*C1*B_d+b^2*C2*B_d-(a*Cmz1-b*Cmz2)*B_prime-hG*(fo+f1*V^2)*(C1*a-C2*b)*B_d);
% Nd_d=-C1*a*B_d+Cmz1*B_prime+hG*(fo+f1*V^2)*C1*B_d;

% Coefficients for (total) ground restoring moment (Mk) about KPA
Mb=-C1*rl*tan(nu)+Cmz1*cos(sqrt(nu^2+lambda^2));
Mr=Mb*a/V;
Md=-Mb-Fz*d*sin(lambda);
% ignore tire transients
% Mb_d=C1*B_d*rl*tan(nu)-Cmz1*B_prime*cos(sqrt(nu^2+lambda^2)); %depends on transient tire model
% Mr_d=Mb_d*a/V;
% Md_d=-Mb_d;
%

%driver data
tau=0.2; % driver lag time constant, use value given in problem.
Kd=100;% Nm/rad, driver gain (starting value, need to tune this as desired)

%Compute double lane change reference track: Cosine Y form
XL=150;% m, total distance
dx=0.1;
X=0:dx:XL;
V=100/3.6;
time = linspace(0,XL/V,1501);
for i=1:1:length(X)
    if X(i)<15
        Y(i)=0;
        phi_o(i)=0;
    elseif (X(i)>=15)&&(X(i)<45)
        Y(i)=3.5/2*(1-cos(pi/30*(X(i)-15)));
        phi_o(i)=atan(3.5*pi/60*sin(pi/30*(X(i)-15)));
    elseif (X(i)>=45)&&(X(i)<70)
        phi_o(i)=0;
        Y(i)=3.5;
    elseif (X(i)>=70)&&(X(i)<95)
        phi_o(i)=-atan(3.5*pi/50*sin(pi/25*(X(i)-70)));
        Y(i)=3.5/2*(1+cos(pi/25*(X(i)-70)));
    elseif (X(i)>=95)&&(X(i)<=XL)
        phi_o(i)=0;
        Y(i)=0;
    end
end
Y_l = Y(151:end);
constant = ones(1,150);
constant = Y(end)*constant;
Y_l = [Y_l,constant];
subplot(2,1,1);
plot(X,phi_o);
subplot(2,1,2);
plot(X,Y);
phi_o=timeseries(phi_o,time);
Y = timeseries(Y,time);
Y_l = timeseries(Y_l,time);

Ts = 0.01;
Vx = max(80, 0.01);
w = [Vx/rl Vx/rl Vx/rl Vx/rl];
J = Jz;
lambda_xfl = 200;
lambda_xfr = 200;
lambda_xrl = 200;
lambda_xrr = 200;
Ac = diag([- (m*Vx*rl^2 + 4*w(1)*rl*J)*lambda_xfl, - (m*Vx*rl^2 + 4*w(2)*rl*J)*lambda_xfr, (m*Vx*rl^2 + 4*w(3)*rl*J)*lambda_xrl, - (m*Vx*rl^2 + 4*w(4)*rl*J)*lambda_xrr]) / (m*J*Vx^2);
Bc = eye(4) * (rl / (J * Vx));
C = diag([-lambda_xfr * tr/2, lambda_xfr * tr/2, -lambda_xrl * tr/2, lambda_xrr * tr/2]);
D = 0;
nx = size(Ac,1);
nu = size(Bc,2);
M = [Ac, Bc; zeros(nx, nx+nu)] * Ts;
ExpM = expm(M);
A = ExpM(1:nx, 1:nx);
B = ExpM(1:nx, nx+1:nx+nu);
m = 15; % control and prediction horizon
s_c1 = zeros(m,1);
for i = 1:m
    s_c1 = zeros(1,4);
    for j = 1:i
        s_c1 = s_c1 + C*(A^i);
    end
    if i==1
        s_c = s_c1;
    else
        s_c = [s_c;s_c1];
    end
end
I = ones(m,m);
z_c = zeros(m,1);
for i = 1:m
    for j = 1:m
        if i >= j
            for t = i-j+1
                z_c(i,j) = z_c(i) + C*(A^i-1)*B;
            end
        end
    end
end
x_k = [0.1 0.1 0.1 0.1];
y_k = [40 40 40 40];
P = 0.1;
R = 50*ones(m,1);
e = R - s_c*x_k - I*y_k;
H = z_c'*P'*P*z_c + e'*e;
G = 2*z_c'*P'*P*e;
u = optimvar("u",m,LowerBound=-300,UpperBound=300);
u(m).LowerBound = -Inf;
u(m).UpperBound = Inf;
prevtime = 1:m-1;
nexttime = 2:m;
objec = u'*H*u - G'*u;
qprob = optimproblem(Objective=objec);
opts = optimoptions("quadprog",Algorithm="trust-region-reflective",Display="off");
u0 = 0.5*ones(m,1);
u00 = struct("u",u0);
[sol,qfval,qexitflag,qoutput] = solve(qprob,u00,Options=opts);
plot(sol.x,"b-");
xlabel("Index");
ylabel("x(index)");