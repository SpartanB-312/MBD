function P = gammap1(ai,bi,cj,Ai,Aj,wi,wj)
% Parallel axes: cj is normal to both ai and bi.
    P = [gammad1(ai,cj,Ai,Aj,wi,wj);
         gammad1(bi,cj,Ai,Aj,wi,wj)];
end
