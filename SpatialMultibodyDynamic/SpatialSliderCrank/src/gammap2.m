function P = gammap2(ai,bi,Ai,Aj,wi,wj,vi,vj,si,sj,dij)
% Point on a line: dij = rj + Aj*sj - ri - Ai*si.
    P = [gammad2(ai,Ai,Aj,wi,wj,vi,vj,si,sj,dij);
         gammad2(bi,Ai,Aj,wi,wj,vi,vj,si,sj,dij)];
end
