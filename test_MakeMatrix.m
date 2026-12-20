function test_MakeMatrix()
% Run in MATLAB from the folder containing MakeMatrix.m.
rng(42); tol=1e-8;
for k=1:20
    for n=1:6
        [v,M]=MakeMatrix.normvec(n); assert(v.'*v==M^2)
    end
    d=randi([-5,5]); [A,L,U]=MakeMatrix.detmat(4,d);
    assert(isequal(A,L*U) && abs(det(A)-d)<tol)
    for r=0:3
        [A,Z]=MakeMatrix.rankmat(4,3,r);
        assert(rank(A)==r && size(Z,2)==3-r && all(all(A*Z==0)))
        [A,b,x,Z]=MakeMatrix.linsys(4,3,r,true);
        assert(all(A*x==b) && all(all(A*Z==0)))
        [A,b]=MakeMatrix.linsys(4,3,r,false);
        assert(rank([A,b])==r+1)
    end
    [g,p]=MakeMatrix.vectorcontent([1/2;3/4;0]);
    assert(abs(g-1/4)<tol && isequal(p,[2;3;0]))
    K=[1;2;-1]; A=MakeMatrix.kernelmat(K,3);
    assert(rank(A)==2 && all(A*K==0))
    Z=MakeMatrix.integerNull(A); assert(size(Z,2)==1 && all(A*Z==0))
    Z=MakeMatrix.modkernel([2,0],6);
    assert(size(Z,2)==12 && all(all(mod([2,0]*Z,6)==0)))
    assert(MakeMatrix.signperm([2 1 3])==-1)
    V=[1,0;2,1;3,-2]; G=MakeMatrix.gencross(V);
    assert(isequal(G,cross(V(:,1),V(:,2))))
    G=MakeMatrix.gencross([V;1,2]);
    assert(isequal(G,-G.') && all(all([V;1,2].'*G==0)))
    Q=MakeMatrix.cayley(3); assert(norm(Q.'*Q-eye(3),'fro')<tol)
    [A,Q,R]=MakeMatrix.qrproblem(4,3);
    assert(norm(Q.'*Q-eye(3),'fro')<tol && norm(A-Q*R,'fro')<tol)
    [H,s]=MakeMatrix.house([3;4]);
    assert(norm(H*[3;4]-[s;0])<tol && norm(H.'*H-eye(2),'fro')<tol)
    [A,Q,R]=MakeMatrix.houseqr(5,3);
    assert(norm(Q.'*Q-eye(5),'fro')<tol && norm(A-Q*R,'fro')<tol)
    [A,d,x]=MakeMatrix.leontief(4);
    assert(all(d>0) && norm((eye(4)-A)*x-d)<tol)
    [y,b,r,A]=MakeMatrix.lsline((-2:2).');
    assert(norm(A.'*r)<tol && norm(A\y-b)<tol)
    M=[4,2;2,5]; z=[1;2]; [A,y]=MakeMatrix.normaleq(M,z,4);
    assert(norm(A.'*A-M,'fro')<tol && norm(A.'*y-z)<tol)
    [A,J,P]=MakeMatrix.jordan([2,2;-1,1]);
    assert(all(all(A*P==P*J)))
    Q=MakeMatrix.rotation([0;0;1],pi/2);
    assert(norm(Q-[0,-1,0;1,0,0;0,0,1],'fro')<tol)
    v=[1;2;3]; Q=MakeMatrix.rotcayley(v);
    assert(norm(Q*v-v)<tol && abs(det(Q)-1)<tol)
    [A,Q]=MakeMatrix.symmetric([1;2;3]);
    assert(norm(A*Q-Q*diag([1;2;3]),'fro')<tol)
    [~,P,d]=MakeMatrix.orthoint(3);
    [A,l,Q]=MakeMatrix.symint(P,d,6);
    assert(all(A(:)==fix(A(:))) && norm(A*Q-Q*diag(l),'fro')<tol)
    [A,v,H]=MakeMatrix.odeproblem();
    assert(norm(A*v-H.lambda*v)<tol && all(H.y0==H.a*v))
end
disp('All MakeMatrix checks passed.')
end
