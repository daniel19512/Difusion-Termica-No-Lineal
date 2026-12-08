function [x,u,perfiles,info] = resolver(N,M,T,caso,metodo,guardar,rprueba)
% V(j+1) aproxima u(x_j,t_n); N subintervalos, M pasos.
% FTCS ('E') o BTCS ('I'), A(s)=s*abs(s)/2 (igual a s^2/2 si s>=0).
if nargin<6, guardar=[]; end
if nargin<7, rprueba=[]; end
x=linspace(0,1,N+1)'; h=1/N; k=T/M; r=k/h^2;
A=@(v) v.*abs(v)/2;
switch caso
    case 'A'
        exacta=@(t) (1+x).^2/(4-6*t); u=exacta(0);
        frontera=@(t) [1;4]/(4-6*t);
    case 'V' % Verificacion con solucion afin exacta
        exacta=@(t) 1+x/2+t/4; u=exacta(0); frontera=@(t) [1;1.5]+t/4;
    case 'B'
        u=1+0.5*sin(pi*x).^8; frontera=@(~) [1;1];
    case 'C'
        u=max(1-16*(x-.5).^2,0).^2; frontera=@(~) [0;0];
    case 'S'
        phi=sin((N-1)*pi*x); u=1+1e-6*phi; frontera=@(~) [1;1];
        assert(abs(r-rprueba)<1e-12);
    otherwise, error('Caso desconocido');
end
u([1,end])=frontera(0);
K=spdiags([ones(N-1,1),-2*ones(N-1,1),ones(N-1,1)],-1:1,N-1,N-1);
D=@(v) v(1:end-2)-2*v(2:end-1)+v(3:end);
perfiles=zeros(N+1,length(guardar)); perfiles(:,guardar==0)=repmat(u,1,sum(guardar==0));
info.iter=0; info.res=0; info.min=min(u); info.max=max(u); info.err=0;
for n=1:M
    old=u; g=frontera(n*k);
    if metodo=='E'
        u(2:N)=old(2:N)+r*D(A(old)); u([1,end])=g;
    elseif metodo=='I'
        u([1,end])=g; convergio=false;
        for it=1:30
            F=u(2:N)-old(2:N)-r*D(A(u)); res=norm(F,inf);
            if res<=1e-12, convergio=true; break; end
            J=speye(N-1)-r*K*spdiags(abs(u(2:N)),0,N-1,N-1);
            delta=-(J\F); alpha=1; aceptado=false;
            for ls=1:40
                z=u; z(2:N)=u(2:N)+alpha*delta;
                if norm(z(2:N)-old(2:N)-r*D(A(z)),inf)<res
                    aceptado=true; break
                end
                alpha=alpha/2;
            end
            assert(aceptado,'Newton: no se redujo el residuo');
            u=z; info.iter=info.iter+1;
        end
        assert(convergio,'Newton: se agoto el maximo de iteraciones');
        info.res=max(info.res,res);
    else, error('Metodo desconocido'); end
    info.min=min(info.min,min(u)); info.max=max(info.max,max(u));
    if exist('exacta','var'), info.err=max(info.err,norm(u-exacta(n*k),inf)); end
    if any(guardar==n), perfiles(:,guardar==n)=repmat(u,1,sum(guardar==n)); end
end
info.iter=info.iter/M;
end
