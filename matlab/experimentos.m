%% Difusion no lineal: ejecutar este script desde cualquier carpeta.
% DIFUSION_RESULTADOS permite dirigir una ejecucion de prueba a otra carpeta.
clear; close all; clc;
base=fileparts(mfilename('fullpath')); addpath(base);
out=getenv('DIFUSION_RESULTADOS');
if isempty(out), out=fullfile(base,'resultados_matlab'); end
if ~exist(out,'dir'), mkdir(out); end
Ns=[10 20 40 80 160 320 640]; T=.1; met='EI'; EA=zeros(12,8); DB=zeros(12,4);
B=cell(2,7); L1=@(v,N) sum(abs(v(2:end-1)))/N;
for j=1:7
    N=Ns(j); M=N^2/2;
    for a=1:2
        if j<=6
            [x,u,~,s]=resolver(N,M,T,'A',met(a)); e=u-(1+x).^2/3.4;
            EA(2*(j-1)+a,:)=[a,N,M,L1(e,N),norm(e,inf),s.err,s.iter,s.res];
        end
        [x,u,P,s]=resolver(N,M,T,'B',met(a),[0 M/10 M/2 M]); B{a,j}=u;
        if N==80 && a==2
            f1=figura_clara();
            plot(x,P,'LineWidth',2); grid on; xlabel('x'); ylabel('u(x,t)');
            legend('t=0','t=0.01','t=0.05','t=0.10','Location','best');
            title('Caso B: perfiles de temperatura');
            exportar_figura(f1,out,'b_perfiles');
            disp(s);
        end
    end
end
for a=1:2
    for j=1:6
        N=Ns(j); d=B{a,j}-B{a,j+1}(1:2:end);
        DB((a-1)*6+j,:)=[a,N,L1(d,N),norm(d,inf)];
    end
end
writetable(array2table(EA,'VariableNames',{'metodo','N','M','L1_final','Linf_final','Linf_global','Newton_medio','residuo_max'}),fullfile(out,'caso_A.csv'));
writetable(array2table(DB,'VariableNames',{'metodo','N','L1_diferencia','Linf_diferencia'}),fullfile(out,'caso_B.csv'));

f2=figura_clara();
loglog(1./Ns(1:6),EA(1:2:end,4),'o-','LineWidth',2,'MarkerSize',7); hold on;
loglog(1./Ns(1:6),EA(2:2:end,4),'s--','LineWidth',2,'MarkerSize',7);
loglog(1./Ns(1:6),.01./Ns(1:6).^2,':k','LineWidth',2);
grid on; xlabel('h'); ylabel('Error final L^1 discreta');
legend('FTCS','BTCS','pendiente 2','Location','best');
title('Caso A: convergencia espacial');
exportar_figura(f2,out,'a_error');

for a=1:2
    [~,~,~,s]=resolver(20,400,.1,'V',met(a)); fprintf('Verificacion afin %s error global = %.16g\n',met(a),s.err);
end
%% Refinamiento temporal, espacio fijo
Ms=[10 20 40 80 160 320 640]; V=cell(1,7); DT=zeros(6,3);
for j=1:7, [~,V{j}]=resolver(80,Ms(j),T,'A','I'); end
for j=1:6, d=V{j}-V{j+1}; DT(j,:)=[Ms(j),L1(d,80),norm(d,inf)]; end
writetable(array2table(DT,'VariableNames',{'M','L1_diferencia','Linf_diferencia'}),fullfile(out,'tiempo.csv'));
%% Estabilidad: una perturbacion de frecuencia alta sobre u=1.
N=40; x=linspace(0,1,N+1)'; phi=sin((N-1)*pi*x); rr=[.25 .6 .6]; mm='EEI'; S=zeros(3,4);
f3=figura_clara(); hold on;
for a=1:3
    r=rr(a); [~,~,P]=resolver(N,15,15*r/N^2,'S',mm(a),0:15,r);
    amp=abs(phi'*(P-1)/(phi'*phi))/1e-6; amp(1)=1;
    if mm(a)=='E', G=1-4*r*sin((N-1)*pi/(2*N))^2; else, G=1/(1+4*r*sin((N-1)*pi/(2*N))^2); end
    S(a,:)=[1+(mm(a)=='I'),r,G,amp(end)];
    semilogy(0:15,max(amp,realmin),'o-','LineWidth',2,'MarkerSize',6);
end
set(gca,'YScale','log'); grid on; xlabel('Paso n'); ylabel('Amplitud relativa del modo');
legend('FTCS r=.25','FTCS r=.6','BTCS r=.6','Location','best');
title('Estabilidad de una perturbacion oscilatoria');
exportar_figura(f3,out,'estabilidad');
writetable(array2table(S,'VariableNames',{'metodo','r','G_lineal','amplitud_n15'}),fullfile(out,'estabilidad.csv'));
%% Difusion degenerada: no se presupone orden clasico en la interfaz.
for N=[100 200]
    M=N^2/20; [x,u,P,s]=resolver(N,M,.01,'C','E',[0 M]);
    fprintf('C N=%d integral termica inicial %.16g final %.16g min %.16g max %.16g\n',N,trapz(x,P(:,1)),trapz(x,u),min(u),max(u));
end
f4=figura_clara();
plot(x,P(:,1),'--','LineWidth',2); hold on;
plot(x,u,'-','LineWidth',2);
grid on; xlabel('x'); ylabel('u(x,t)'); legend('Inicial','t=0.01','Location','best');
title('Difusion de un pulso termico');
exportar_figura(f4,out,'degenerada');
disp(EA); disp(DB); disp(DT); disp(S);

%% E7: error frente al trabajo (sin tiempos de reloj)
C=zeros(8,7); j=0;
for a=1:2
    if a==1, Ms=[1600 3200 6400]; else, Ms=[160 320 640 1600 3200]; end
    for M=Ms
        [x,u,~,s]=resolver(80,M,.1,'A',met(a)); e=u-(1+x).^2/3.4; j=j+1;
        C(j,:)=[a,80,M,L1(e,80),norm(e,inf),round(s.iter*M),79*M];
    end
end
writetable(array2table(C,'VariableNames',{'metodo','N','M','L1_final','Linf_final','correcciones_totales','actualizaciones_nodales'}),fullfile(out,'coste.csv'));

function fig = figura_clara()
    fig=figure('Color','w', ...
        'DefaultAxesColorOrder',[0 .447 .741; .850 .325 .098; ...
        .929 .694 .125; .494 .184 .556]);
end

function exportar_figura(figHandle,outDir,nombreBase)
    for ax=reshape(findall(figHandle,'Type','axes'),1,[])
        set(ax,'Color','w','XColor','k','YColor','k','GridColor','k');
        set([ax.XLabel,ax.YLabel,ax.Title],'Color','k');
    end
    for lg=reshape(findall(figHandle,'Type','legend'),1,[])
        set(lg,'Color','w','TextColor','k','EdgeColor','k');
    end
    drawnow;
    set(figHandle,'InvertHardcopy','off');
    exportgraphics(figHandle,fullfile(outDir,[nombreBase '.pdf']), ...
        'ContentType','vector','BackgroundColor','white');
    exportgraphics(figHandle,fullfile(outDir,[nombreBase '.png']), ...
        'Resolution',300,'BackgroundColor','white');
end
