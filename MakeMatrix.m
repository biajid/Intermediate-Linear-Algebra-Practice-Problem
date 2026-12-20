classdef MakeMatrix
    % Small linear algebra practice problems with known answers.
    % Independent MATLAB implementation inspired by John D. Steele (2003),
    % "Setting Linear Algebra Problems" and the companion Maple routines.
    % Base MATLAB; no Symbolic Math Toolbox needed. Use small dimensions.
    methods (Static)
        function [v,M] = normvec(n)
            % Integer column with integer Euclidean norm.
            assert(isscalar(n) && n>=1 && n==fix(n),'Positive dimension required.');
            switch n
                case 1
                    v = randi([1,4]);
                case 2
                    u = randi([2,4]); w = randi([1,u-1]);
                    v = [u^2-w^2;2*u*w];
                case 3
                    V = [1 2 1;2 3 4;2 6 8];
                    v = V(:,randi(3));
                otherwise
                    v = [ones(4,1);zeros(n-4,1)];
            end
            v = v(randperm(n));
            v = v(:).*(2*randi([0,1],n,1)-1);
            M = round(norm(v));
            assert(sum(v.^2)==M^2);
        end

        function [A,L,U] = detmat(n,d)
            % A=L*U with det(L)=1 and det(U)=d.
            assert(isscalar(n) && n>=1 && n==fix(n));
            assert(isscalar(d) && isfinite(d) && isreal(d));
            L = eye(n)+tril(randi([-1,1],n),-1);
            U = eye(n)+triu(randi([-1,1],n),1);
            j = randi(n); U(j,j)=d;
            A = L*U;
        end

        function [A,Z,L,R] = rankmat(m,n,r)
            % Prescribe rank r and return an integer null-space basis Z.
            assert(all([m,n,r]==fix([m,n,r])) && m>=1 && n>=1);
            assert(r>=0 && r<=min(m,n));
            L = MakeMatrix.detmat(m,1);
            R = MakeMatrix.detmat(n,1);
            N = zeros(m,n);
            N(1:r,1:r)=eye(r);
            A = L*N*R;
            E = eye(n);
            Z = round(R\E(:,r+1:n)); % R is integer unimodular
            assert(all(all(A*Z==0)),'Numerical construction failed.');
        end

        function [A,b,xstar,Z] = linsys(m,n,r,consistent)
            % consistent=true: xstar+Z*c is the known solution.
            % consistent=false: rank([A b])=rank(A)+1, xstar=[].
            if nargin<4, consistent=true; end
            [A,Z,L] = MakeMatrix.rankmat(m,n,r);
            xstar = randi([-3,3],n,1);
            b = A*xstar;
            if ~consistent
                assert(r<m,'Inconsistency needs r<m.');
                b = b+L(:,r+1);
                xstar=[];
            end
        end

        function [g,p] = vectorcontent(v)
            % v=g*p, p primitive integer (g>0 for nonzero rational v).
            % Small rational double inputs only; rat recovers fractions.
            v=v(:);
            assert(isreal(v) && all(isfinite(v)));
            if isempty(v) || all(v==0), g=0; p=v; return; end
            tol=1e-11;
            [num,den]=rat(v,tol);
            d=1;
            for j=1:numel(den)
                d=lcm(d,den(j));
                assert(d<=1e6,'Denominator too large for this exercise.');
            end
            p=round(num.*(d./den));
            assert(max(abs(p))<=1e9 && norm(v-p/d,inf)<=1e-9);
            h=0;
            for j=1:numel(p), h=gcd(h,abs(p(j))); end
            p=p/h; g=h/d;
        end

        function B = rowprimitive(A)
            B=A;
            for i=1:size(A,1)
                [~,p]=MakeMatrix.vectorcontent(A(i,:));
                B(i,:)=p.';
            end
        end

        function Z = integerNull(A)
            % Basis of null(A) for small integer A, using rref and rat.
            assert(isreal(A) && all(isfinite(A(:))) && all(A(:)==fix(A(:))), ...
                'Use small integer matrices.');
            [m,n]=size(A);
            if m==0, Z=eye(n); return; end
            if n==0, Z=zeros(0,0); return; end
            [R,piv]=rref(A);
            free=setdiff(1:n,piv);
            Z=zeros(n,numel(free));
            Z(free,:)=eye(numel(free));
            Z(piv,:)=-R(1:numel(piv),free);
            for j=1:size(Z,2)
                [~,z]=MakeMatrix.vectorcontent(Z(:,j));
                Z(:,j)=z;
            end
            assert(all(all(A*Z==0)), ...
                'Rational recovery failed; use smaller integers.');
        end

        function A = kernelmat(K,m)
            % Columns of integer K span the desired kernel.
            % m (optional) >= n-rank(K); minimum rows by default.
            n=size(K,1);
            N=MakeMatrix.integerNull(K.');
            A=N.';
            r=size(A,1);
            if nargin<2, m=r; end
            assert(m==fix(m) && m>=r,'Need at least n-rank(K) rows.');
            if m>r
                A=[A;randi([-2,2],m-r,r)*A];
            end
            if r>0 && m>0
                A=MakeMatrix.detmat(m,1)*A; % disguise without changing kernel
            end
            assert(size(A,2)==n && all(all(A*K==0)));
        end

        function R = modmatrix(A,q)
            assert(isscalar(q) && q>=2 && q==fix(q));
            R=mod(A,q);
        end

        function Z = modkernel(A,q)
            % Exhaustive solutions in (Z/qZ)^n, including zero.
            % Columns are all solutions, NOT a vector-space basis.
            assert(isscalar(q) && q>=2 && q==fix(q));
            assert(all(A(:)==fix(A(:))));
            n=size(A,2);
            assert(q^n<=2e5,'Search too big: use smaller q or n.');
            t=0:q^n-1;
            Z=zeros(n,numel(t));
            for j=1:n
                Z(j,:)=mod(floor(t/q^(j-1)),q);
            end
            Z=Z(:,all(mod(A*Z,q)==0,1));
        end

        function s = signperm(p)
            p=p(:).';
            assert(isequal(sort(p),1:numel(p)),'Not a permutation.');
            k=0;
            for j=1:numel(p), k=k+sum(p(j+1:end)<p(j)); end
            s=(-1)^k;
        end

        function G = gencross(V)
            % V is n-by-(n-1) or n-by-(n-2), vectors in columns.
            % First case: vector orthogonal to V. Second: skew matrix,
            % every column orthogonal to V. Determinants of minors.
            [n,k]=size(V);
            assert(n>=2 && (k==n-1 || k==n-2));
            if k==n-1
                G=zeros(n,1);
                for i=1:n
                    G(i)=(-1)^(i+1)*det(V(setdiff(1:n,i),:));
                end
            else
                G=zeros(n,n);
                for i=1:n
                    for j=i+1:n
                        G(i,j)=(-1)^(i+j+1)*det(V(setdiff(1:n,[i,j]),:));
                        G(j,i)=-G(i,j);
                    end
                end
            end
            if all(V(:)==fix(V(:))), G=round(G); end
        end

        function [Q,S] = cayley(M)
            % M may be a dimension or a real square matrix.
            if isscalar(M)
                assert(M>=1 && M==fix(M));
                M=randi([-2,2],M);
            end
            assert(isreal(M) && size(M,1)==size(M,2));
            S=M-M.';
            I=eye(size(S,1));
            Q=(I+S)/(I-S);
        end

        function [Q,P,d] = orthoint(n)
            % Rational orthogonal Q=P/d from an integer reflector.
            assert(n>=1 && n==fix(n));
            w=2*randi([0,1],n,1)-1;
            d=w.'*w;
            P=d*eye(n)-2*w*w.';
            Q=P/d;
        end

        function [A,Q,R] = qrproblem(m,n)
            % Integer A with known thin QR, diag(R)>0.
            assert(m>=n && n>=1 && m==fix(m) && n==fix(n));
            [~,P,d]=MakeMatrix.orthoint(m);
            Q=P(:,1:n)/d;
            T=diag(randi([1,3],n,1))+triu(randi([-2,2],n),1);
            A=P(:,1:n)*T;
            R=d*T;
        end

        function [H,s,w] = house(v)
            % Reflect v to s*e1; cancellation-safe sign convention.
            v=v(:); assert(~isempty(v) && isreal(v));
            H=eye(numel(v)); M=norm(v);
            if M==0, s=0; w=v; return; end
            sg=1; if v(1)<0, sg=-1; end
            s=-sg*M;
            w=v; w(1)=w(1)-s;
            H=H-2*(w*w.')/(w.'*w);
        end

        function [A,Q,R] = houseqr(m,n)
            % Reverse Householder QR, small dimensions to limit fractions.
            assert(m>=n && n>=1 && m<=5 && m==fix(m) && n==fix(n));
            Q=eye(m); R0=zeros(m,n);
            for k=1:n
                l=m-k+1;
                if l==1, v=1;
                elseif l==2, v=[3;4];
                elseif l==3, v=[1;2;2];
                else, v=[ones(4,1);zeros(l-4,1)];
                end
                v=v.*(2*randi([0,1],l,1)-1);
                [H,s]=MakeMatrix.house(v);
                G=eye(m); G(k:m,k:m)=H;
                Q=Q*G;
                R0(k,k)=s;
                R0(1:k-1,k)=randi([-2,2],k-1,1);
            end
            [~,den]=rat(Q,1e-12);
            d=1;
            for j=1:numel(den), d=lcm(d,den(j)); end
            assert(d<=1e6,'Denominator too large.');
            R=d*R0; A=round(Q*R);
            assert(norm(A-Q*R,'fro')<=1e-7*max(1,norm(A,'fro')));
        end

        function [A,d,x,C,q] = leontief(n)
            % Rational productive A and integer demand d, output x.
            assert(n>=1 && n==fix(n));
            C=randi([0,3],n);
            q=max(sum(C,2))+2;
            A=C/q;
            x=q*randi([1,2],n,1);
            % Guarantee d>=0 even if output components differ:
            % use stricter scale if needed, keeping x divisible by q.
            k=x/q;
            q=max(q,1+ceil(max((C*k)./k)));
            A=C/q; x=q*k;
            d=q*k-C*k;
            assert(all(d>0));
        end

        function [y,r] = leastsq(A,xstar)
            % Full-column-rank small integer A, integer desired minimizer.
            [m,n]=size(A); xstar=xstar(:);
            assert(m>n && rank(A)==n && numel(xstar)==n);
            Z=MakeMatrix.integerNull(A.');
            for j=1:20
                r=Z*randi([-2,2],size(Z,2),1);
                if any(r~=0), break; end
            end
            if ~any(r~=0), r=Z(:,1); end
            y=A*xstar+r;
        end

        function [y,beta,r,A] = lsline(x,beta)
            % Integer abscissas, at least two distinct, at least 3 points.
            x=x(:); assert(numel(x)>=3 && numel(unique(x))>=2);
            if nargin<2, beta=randi([-4,4],2,1); end
            beta=beta(:); assert(numel(beta)==2);
            A=[ones(numel(x),1),x];
            [y,r]=MakeMatrix.leastsq(A,beta);
        end

        function [A,y] = normaleq(M,z,m)
            % Construct A'*A=M, A'*y=z for a real SPD M.
            n=size(M,1);
            if nargin<3, m=n+1; end
            assert(size(M,2)==n && m>=n && m==fix(m));
            assert(isreal(M) && norm(M-M.','fro')<1e-10);
            z=z(:); assert(numel(z)==n);
            R=chol(M);
            A=[R;zeros(m-n,n)];
            y=[R.'\z;randi([-2,2],m-n,1)];
        end

        function [A,J,P] = jordan(blocks,P)
            % Each row of blocks is [eigenvalue, positive block size].
            assert(size(blocks,2)==2 && ~isempty(blocks));
            sz=blocks(:,2);
            assert(all(sz>=1 & sz==fix(sz)));
            J=zeros(0);
            for k=1:size(blocks,1)
                b=sz(k);
                B=blocks(k,1)*eye(b);
                if b>1, B=B+diag(ones(b-1,1),1); end
                J=blkdiag(J,B);
            end
            n=size(J,1);
            if nargin<2, P=MakeMatrix.detmat(n,1); end
            assert(isequal(size(P),[n,n]) && rank(P)==n);
            A=P*J/P;
            if all(P(:)==fix(P(:))) && all(J(:)==fix(J(:))) ...
                    && abs(abs(det(P))-1)<1e-9
                A=round(A);
                assert(all(all(A*P==P*J)));
            end
        end

        function K = skew(v)
            v=v(:); assert(numel(v)==3);
            K=[0,-v(3),v(2);v(3),0,-v(1);-v(2),v(1),0];
        end

        function Q = rotation(v,theta)
            % Right-handed active rotation by theta radians about v.
            v=v(:); assert(numel(v)==3 && norm(v)>0);
            u=v/norm(v);
            K=MakeMatrix.skew(u);
            Q=eye(3)*cos(theta)+(1-cos(theta))*(u*u.')+sin(theta)*K;
        end

        function Q = rotcayley(v)
            K=MakeMatrix.skew(v);
            Q=(eye(3)+K)/(eye(3)-K);
        end

        function [A,Q] = symmetric(lambda,Q)
            lambda=lambda(:); n=numel(lambda);
            if nargin<2, Q=MakeMatrix.orthoint(n); end
            assert(isreal(lambda) && isreal(Q) && isequal(size(Q),[n,n]));
            assert(norm(Q.'*Q-eye(n),'fro')<=1e-9);
            A=Q*diag(lambda)*Q.';
            A=(A+A.')/2;
        end

        function [A,lambda,Q] = symint(P,d,lim)
            % Search small distinct integer eigenvalues for integer A.
            % P/d is rational orthogonal. Fix lambda(1)=0 up to shift.
            n=size(P,1);
            assert(isequal(size(P),[n,n]) && all(P(:)==fix(P(:))));
            assert(d>=1 && d==fix(d) && isequal(P.'*P,d^2*eye(n)));
            assert(lim>=1 && lim==fix(lim));
            base=2*lim+1;
            assert(base^(n-1)<=2e5,'Search too big.');
            % Random order, bounded exhaustive search.
            for t=randperm(base^(n-1))-1
                lambda=zeros(n,1); k=t;
                for j=2:n
                    lambda(j)=mod(k,base)-lim; k=floor(k/base);
                end
                if numel(unique(lambda))~=n, continue; end
                M=P*diag(lambda)*P.';
                if all(mod(M(:),d^2)==0)
                    A=M/d^2; Q=P/d; return
                end
            end
            error('No distinct integer spectrum in range. Increase lim or use scaled eigenvalues.');
        end

        function [A,v,H] = odeproblem()
            % y'=Ay+exp(lambda*t)*v, y(0)=a*v.
            % Choose a known eigenpair from an integer similarity.
            lambda=randi([-2,2]);
            [A,~,P]=MakeMatrix.jordan([lambda,1;lambda+1,2]);
            v=P(:,1);
            H.lambda=lambda; H.a=randi([-2,2]);
            H.y0=H.a*v;
        end
    end
end
