function P = gammap(ai,bi,cj,Ai,Aj,wi,wj,vi,vj,si,sj,dij)
% Cylindrical pair (P1 and P2). A translational joint also locks twist.
    P = [gammap1(ai,bi,cj,Ai,Aj,wi,wj);
         gammap2(ai,bi,Ai,Aj,wi,wj,vi,vj,si,sj,dij)];
end
