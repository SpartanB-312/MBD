%% Spatial Slider Crank
% [Haug] CAKD-I p396, Exudyn sliderCrank3Dbenchmark
% q = [center of mass; roll; pitch; yaw], v = [global velocity; body omega]
% 1: crank AB, 2: connecting rod BC, 3: slider C
m1 = 0.12; m2 = 0.5; m3 = 2;
J1 = diag([0.0001,0.0001,0.00001]);
J2 = diag([0.0004,0.004,0.004]);
J3 = diag([0.0001,0.0001,0.0001]);
M = blkdiag(m1*eye(3),m2*eye(3),m3*eye(3));
J = blkdiag(J1,J2,J3);
g = [0;0;-9.81];
F = [m1*g;m2*g;m3*g];

%% Initial conditions
lAB = 0.08; lBC = 0.3;
pA = [0;0.1;0.12];
pB = pA + [0;0;lAB];
pC = [sqrt(lBC^2-pB'*pB);0;0];
x2 = (pC-pB)/lBC;
z2 = pB-x2*(x2'*pB);
z2 = z2/norm(z2);
y2 = cross(z2,x2);
R20 = [x2,y2,z2];
omega0 = 6;
fixedVelocity = true; % For a driven cycle use true, omega0 = -2*pi and T = 1.
q10 = [(pA+pB)/2;zeros(3,1)];
q20 = [(pB+pC)/2;atan2(y2(3),z2(3));-asin(x2(3));atan2(x2(2),x2(1))];
q30 = [pC;zeros(3,1)];
% RC + distance selects coincident tips on the positive x branch.
% vC = vB + omegaBC x BC, with slider x perpendicular to rod y.
ex = [1;0;0];
vB = cross(omega0*ex,pB-pA);
u0 = [-Vec2Mat(pC-pB),-ex;cross(y2,ex)',0] \ [-vB;0];
vC = u0(4)*ex;
v10 = [vB/2;omega0*ex];
v20 = [(vB+vC)/2;R20'*u0(1:3)];
v30 = [vC;zeros(3,1)];

%% Integration
h = 1e-3; T = 5; t = 0:h:T; % T = 5 for the full benchmark
alpha = 25; beta = 50;
n = length(t);
q1 = zeros(6,n); q2 = zeros(6,n); q3 = zeros(6,n);
v1 = zeros(6,n); v2 = zeros(6,n); v3 = zeros(6,n);
a1 = zeros(6,n); a2 = zeros(6,n); a3 = zeros(6,n);
Phi = zeros(17+fixedVelocity,n);
PhiT = zeros(size(Phi));
lambda = zeros(size(Phi));
Y = [q10,q20,q30;v10,v20,v30];
rhs = @(time,state) SliderCrankRHS(time,state,M,J,F,pA,lAB,lBC,...
                                  alpha,beta,fixedVelocity,omega0);
for i = 1:n
    [k1,Phi(:,i),PhiT(:,i),lambda(:,i)] = rhs(t(i),Y);
    q1(:,i) = Y(1:6,1); q2(:,i) = Y(1:6,2); q3(:,i) = Y(1:6,3);
    v1(:,i) = Y(7:12,1); v2(:,i) = Y(7:12,2); v3(:,i) = Y(7:12,3);
    a1(:,i) = k1(7:12,1); a2(:,i) = k1(7:12,2); a3(:,i) = k1(7:12,3);
    if i < n
        k2 = rhs(t(i)+h/2,Y+h/2*k1);
        k3 = rhs(t(i)+h/2,Y+h/2*k2);
        k4 = rhs(t(i)+h,Y+h*k3);
        Y = Y+h/6*(k1+2*k2+2*k3+k4);
    end
end

%% Figure
figure(1)
subplot(3,1,1), plot(t,q3(1,:),'-g'), grid on, ylabel('Slider x (m)')
subplot(3,1,2), plot(t,q1(4,:)), grid on, ylabel('Crank angle (rad)')
subplot(3,1,3), plot(t,v1(4,:)), grid on, ylabel('Crank speed (rad/s)')
xlabel('Time (s)')
