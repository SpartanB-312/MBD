function [dY,Phi,PhiT,lambda] = SliderCrankRHS(t,Y,M,J,F,pA,lAB,lBC,...
                                              alpha,beta,fixedVelocity,omega0)
    E = eye(3); O = zeros(3); o = zeros(3,1);
    x = E(:,1); y = E(:,2); z = E(:,3);
    H = [y,z]';
    r1 = Y(1:3,1); r2 = Y(1:3,2); r3 = Y(1:3,3);
    R1 = CgaCal(Y(4,1),Y(5,1),Y(6,1));
    R2 = CgaCal(Y(4,2),Y(5,2),Y(6,2));
    R3 = CgaCal(Y(4,3),Y(5,3),Y(6,3));
    w1 = Y(10:12,1); w2 = Y(10:12,2); w3 = Y(10:12,3);
    s1A = -lAB/2*z; s1B = -s1A;
    s2B = -lBC/2*x; s2C = -s2B;

    % C: rod y is perpendicular to slider x; the rod tip lies on slider x.
    % Lock axial sliding with the distance from rod B to slider C.
    % Leble (2016), Sec. 8.2, Table 8.3. Use the positive x branch.
    d32 = r2+R2*s2C-r3;
    d23 = r3-r2-R2*s2B;
    H3 = H*R3';
    % A revolute (5), B spherical (3), C RC (3) + distance (1), guide (5)
    Phi = [r1+R1*s1A-pA;
           H*R1*x;
           r2+R2*s2B-r1-R1*s1B;
           (R3*x)'*(R2*y);
           H3*d32;
           d23'*d23-lBC^2;
           H*R3*x;
           H*r3;
           y'*R3*z];
    Phixyz = [E,O,O;
              zeros(2,9);
              -E,E,O;
              zeros(1,9);
              zeros(2,3),H3,-H3;
              o',-2*d23',2*d23';
              zeros(2,9);
              zeros(2,6),H;
              zeros(1,9)];
    Phipi = [-R1*Vec2Mat(s1A),O,O;
             -H*R1*Vec2Mat(x),zeros(2,6);
             R1*Vec2Mat(s1B),-R2*Vec2Mat(s2B),O;
             o',-(R3*x)'*R2*Vec2Mat(y),-(R2*y)'*R3*Vec2Mat(x);
             zeros(2,3),-H3*R2*Vec2Mat(s2C),H*Vec2Mat(R3'*d32);
             o',2*d23'*R2*Vec2Mat(s2B),o';
             zeros(2,6),-H*R3*Vec2Mat(x);
             zeros(2,9);
             zeros(1,6),-y'*R3*Vec2Mat(z)];
    Phit = zeros(17,1);
    P = [gammas(E,R1,o,w1,pA,s1A);
         gammap1(y,z,x,E,R1,o,w1);
         gammas(R1,R2,w1,w2,s1B,s2B);
         gammarc(x,y,z,y,R3,R2,w3,w2,Y(7:9,3),Y(7:9,2),o,s2C,d32);
         gammass(R2,R3,w2,w3,Y(7:9,2),Y(7:9,3),s2B,o,d23);
         gammap(y,z,x,E,R3,o,w3,o,Y(7:9,3),o,o,r3);
         gammad1(y,z,E,R3,o,w3)];
    if fixedVelocity
        Phi(end+1,1) = Y(4,1)-omega0*t;
        Phixyz(end+1,:) = zeros(1,9);
        Phipi(end+1,:) = [x',zeros(1,6)];
        Phit(end+1,1) = -omega0;
        P(end+1,1) = gammatheta(E,R1,o,w1,x);
    end

    % Baumgarte stabilization and Newton-Euler equations
    v = reshape(Y(7:9,:),9,1);
    w = [w1;w2;w3];
    PhiT = Phixyz*v+Phipi*w+Phit;
    P1 = P-2*alpha*PhiT-beta^2*Phi;
    N = -blkdiag(Vec2Mat(w1),Vec2Mat(w2),Vec2Mat(w3))*J*w;
    LHS = [M,zeros(9),Phixyz';
           zeros(9),J,Phipi';
           Phixyz,Phipi,zeros(length(Phi))];
    RHS = [F;N;P1];
    X = LHS \ RHS;
    lambda = X(19:end);
    D1 = AngleRateDCal(Y(4,1),Y(5,1));
    D2 = AngleRateDCal(Y(4,2),Y(5,2));
    D3 = AngleRateDCal(Y(4,3),Y(5,3));
    dY = [Y(7:9,:);
          D1*w1,D2*w2,D3*w3;
          reshape(X(1:9),3,3);
          reshape(X(10:18),3,3)];
end
