function P = gammarc(hi,ai,bi,hj,Ai,Aj,wi,wj,vi,vj,si,sj,dij)
% Revolute-cylindrical pair: cylindrical axis hi, revolute axis hj.
% ai and bi span the plane normal to hi. Axial sliding remains free.
    P = [gammad1(hi,hj,Ai,Aj,wi,wj);
         gammap2(ai,bi,Ai,Aj,wi,wj,vi,vj,si,sj,dij)];
end
