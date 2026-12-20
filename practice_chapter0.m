function practice_chapter0(topic,seed)
% Generate a problem, then show its known answer after you press Enter.
% Example: practice_chapter0('least squares',42)
if nargin<1
    fprintf(['Topics: determinant, system, kernel, qr, householder,\n' ...
        'least squares, jordan, symmetric, rotation, leontief,\n' ...
        'modular, exponential, ode, normal equations\n']);
    topic=input('Choose a topic: ','s');
end
if nargin>=2, rng(seed); end
switch lower(strtrim(topic))
    case 'determinant'
        d=randi([-5,5]); [A,L,U]=MakeMatrix.detmat(3,d);
        disp('Compute det(A).'); disp(A)
        pauseAnswer(); disp('det(A) ='); disp(d)
        disp('A = L*U, with L and U:'); disp(L); disp(U)
    case 'system'
        mode=randi(3); r=2+(mode==1); ok=(mode~=3);
        [A,b,x,Z]=MakeMatrix.linsys(3,3,r,ok);
        disp('Solve Ax=b or prove that it is inconsistent. [A b]:'); disp([A,b])
        pauseAnswer()
        if ~ok, disp('No solution. rank([A b]) > rank(A).');
        else
            disp('A particular solution:'); disp(x)
            if isempty(Z), disp('Unique solution.');
            else, disp('General solution x + Z*c, where Z ='); disp(Z); end
        end
    case 'kernel'
        K=[1;2;-1].*(2*randi([0,1],3,1)-1);
        A=MakeMatrix.kernelmat(K,3);
        disp('Find a basis for null(A).'); disp(A)
        pauseAnswer(); disp('One basis:'); disp(K)
    case 'qr'
        [A,Q,R]=MakeMatrix.qrproblem(4,3);
        disp('Find the thin QR with positive diagonal in R.'); disp(A)
        pauseAnswer(); disp('Q ='); disp(Q); disp('R ='); disp(R)
    case 'householder'
        [A,Q,R]=MakeMatrix.houseqr(3,2);
        disp('Find a full QR by Householder reflections.'); disp(A)
        pauseAnswer(); disp('Q ='); disp(Q); disp('R ='); disp(R)
    case 'least squares'
        x=(-2:2).'; [y,beta,r]=MakeMatrix.lsline(x);
        disp('Fit y = beta(1) + beta(2)*x. Data [x y]:'); disp([x,y])
        pauseAnswer(); disp('beta ='); disp(beta)
        disp('Residual y - A*beta ='); disp(r)
    case 'jordan'
        lambda=randi([-2,2]);
        [A,J,P]=MakeMatrix.jordan([lambda,2;lambda+1,1]);
        disp('Find the Jordan form and a Jordan basis.'); disp(A)
        pauseAnswer(); disp('J ='); disp(J); disp('One P ='); disp(P)
    case 'symmetric'
        [~,P,d]=MakeMatrix.orthoint(3);
        [A,lambda,Q]=MakeMatrix.symint(P,d,6);
        disp('Orthogonally diagonalize A.'); disp(A)
        pauseAnswer(); disp('Eigenvalues (corresponding to columns of Q):')
        disp(lambda); disp('Q ='); disp(Q)
    case 'rotation'
        v=randi([-1,1],3,1); if ~any(v), v=[0;0;1]; end
        Q=MakeMatrix.rotcayley(v);
        disp('Find the axis and angle of this rotation:'); disp(Q)
        pauseAnswer(); disp('Oriented axis:'); disp(v/norm(v))
        disp('Angle (radians):'); disp(2*atan(norm(v)))
    case 'leontief'
        [A,d,x,C,q]=MakeMatrix.leontief(3);
        fprintf('Solve (I-C/%d)*x=d, where C=\n',q); disp(C)
        disp('d ='); disp(d)
        pauseAnswer(); disp('Output x ='); disp(x)
    case 'modular'
        A=[2,randi([0,5]);0,0]; q=6;
        disp('Find all solutions to Ax=0 modulo 6.'); disp(A)
        pauseAnswer(); disp('Each column is a solution:')
        disp(MakeMatrix.modkernel(A,q))
    case 'exponential'
        [A,~,~]=MakeMatrix.jordan([0,3]);
        disp('Compute exp(t*A) for arbitrary t.'); disp(A)
        pauseAnswer(); disp('I + t*A + (t^2/2)*A^2')
        disp('Coefficient of t^2:'); disp(A^2/2)
    case 'ode'
        [A,v,H]=MakeMatrix.odeproblem();
        disp('Solve y'' = A*y + exp(lambda*t)*v, y(0)=y0.')
        disp('A ='); disp(A); disp('v ='); disp(v)
        fprintf('lambda = %d\n',H.lambda); disp('y0 ='); disp(H.y0)
        pauseAnswer()
        fprintf('y(t) = (%d + t)*exp(%d*t)*v\n',H.a,H.lambda)
    case 'normal equations'
        M=[4,2;2,5]; z=randi([-4,4],2,1);
        [A,y]=MakeMatrix.normaleq(M,z,3);
        disp('Find the least-squares solution of A*x=y. [A y]:'); disp([A,y])
        pauseAnswer(); disp('Normal matrix M ='); disp(M)
        disp('A''*y ='); disp(z); disp('Solution ='); disp(M\z)
    otherwise
        error('Unknown topic. Call practice_chapter0() for the menu.');
end
end

function pauseAnswer()
input('Solve it first. Press Enter to reveal the answer. ','s');
end
