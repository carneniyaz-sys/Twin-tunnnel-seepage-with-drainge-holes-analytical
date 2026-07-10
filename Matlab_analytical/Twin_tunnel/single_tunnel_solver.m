% % Copyright © 2026 Prof. Zhongxuan Yang's Research Group.
% % School of Civil Engineering and Architecture, Zhejiang University.
% % All rights reserved.  
% % This MATLAB computational framework and the associated manuscript titled "Analytical solution for seepage field around twin parallel lined tunnels with arbitrary drainage holes" are the exclusive intellectual property of Prof. Zhongxuan Yang's research team at Zhejiang University.  
% % Permission is hereby granted, free of charge, to any person obtaining a copy of this software and associated documentation files, to use, copy, and modify the code strictly for academic, peer-review, and non-commercial research purposes, subject to the following condition:
% % Any academic publication, public presentation, technical report, or derivative algorithmic work that utilizes this codebase or its underlying analytical derivations, in whole or in part, must provide appropriate and explicit citation to the original manuscript. Distribution of this code for commercial purposes without prior written consent from the copyright holders is strictly prohibited.

function [HH_hole,HHI,HHJ,vI_x,vI_y,vJ_x,vJ_y, QQ_chenqi] = single_tunnel_solver(h,r,N,D,cita,hn,hw,N0,N_keci,N_yita,N_other,center_other, F_grad)
% Encapsulated single tunnel solver (Includes global conservative hydraulic gradient inversion + pure singularity fallback)

    if nargin < 13 || isempty(F_grad)
        F_grad_val = 0;
    else
        % Enforce global average to ensure consistent regional bias and prevent step tearing
        F_grad_val = F_grad(1); 
    end

    % Parameters for the primary conformal mapping
    a=h/r-sqrt((h/r).^2-1);
    A=h*(1-a^2)/(1+a^2);
    
    u=zeros(1,N); v=zeros(1,N);
    for ii=1:1:N
        u(ii)=imag(log((r*cos(cita(ii)-D(ii)/(2*r))+(-h+r*sin(cita(ii)-D(ii)/(2*r))+A)*1i)./...
                  (r*cos(cita(ii)-D(ii)/(2*r))+(-h+r*sin(cita(ii)-D(ii)/(2*r))-A)*1i)));
        v(ii)=imag(log((r*cos(cita(ii)+D(ii)/(2*r))+(-h+r*sin(cita(ii)+D(ii)/(2*r))+A)*1i)./...
                  (r*cos(cita(ii)+D(ii)/(2*r))+(-h+r*sin(cita(ii)+D(ii)/(2*r))-A)*1i)));
        if u(ii)<0; u(ii)=u(ii)+2*pi; end
        if v(ii)<0; v(ii)=v(ii)+2*pi; end
    end
    
    kn = zeros(1,N0); km = zeros(1,N0);
    for nn=1:1:N0
        kn(nn)=-nn*pi/log(a);
        km(nn)=-(nn-0.5)*pi/log(a);
    end

    % --- Core correction term for hydraulic gradient inversion ---
    G_prime_val = log(a) * F_grad_val; 
    
    %% Construct matrix equations to solve ABCDn
    HH=zeros(4*N0*N+2*N0,1);
    for count2=1:1:N
        for nn=4*N0*(count2-1)+1:1:4*N0*(count2-1)+4*N0
            if nn<4*N0*(count2-1)+N0+1
                HH(nn,1)=(-1).^(nn-4*N0*(count2-1)).*((hn(count2)-hw)-G_prime_val)./kn(nn-4*N0*(count2-1));
            elseif (nn>4*N0*(count2-1)+2*N0)&&(nn<4*N0*(count2-1)+3*N0+1)
                HH(nn,1)=(-1).^(nn-4*N0*(count2-1)-2*N0).*((hn(count2)-hw)-G_prime_val)./kn(nn-4*N0*(count2-1)-2*N0);
            else
                HH(nn,1)=0;
            end
        end
    end
    
    %% Coefficient matrix ABCD
    ABCD=zeros(4*N0*N+2*N0,4*N0*N+2*N0);
    for count2=1:1:N
        for nn=4*N0*(count2-1)+1:1:4*N0*(count2-1)+4*N0
            for count1=1:1:N
                for mm=4*N0*(count1-1)+1:1:4*N0*(count1-1)+4*N0
                    if nn<4*N0*(count2-1)+N0+1
                        if mm>4*N0*(count2-1)&&mm<4*N0*(count2-1)+N0+1
                         ABCD(nn,mm)=(-1)^(mm-4*N0*(count2-1)+nn-4*N0*(count2-1))*kn(nn-4*N0*(count2-1))/((kn(nn-4*N0*(count2-1)))^2-(km(mm-4*N0*(count2-1)))^2);
                        elseif mm>4*N0*(count2-1)+N0&&mm<4*N0*(count2-1)+2*N0+1
                            if count2==1
                            ABCD(nn,mm)=(-1)^(mm-4*N0*(count2-1)-N0+nn-4*N0*(count2-1))*kn(nn-4*N0*(count2-1))/((kn(nn-4*N0*(count2-1)))^2-(km(mm-4*N0*(count2-1)-N0))^2)*...
                                cosh(km(mm-4*N0*(count2-1)-N0)*(u(count2)-0));
                            else
                            ABCD(nn,mm)=(-1)^(mm-4*N0*(count2-1)-N0+nn-4*N0*(count2-1))*kn(nn-4*N0*(count2-1))/((kn(nn-4*N0*(count2-1)))^2-(km(mm-4*N0*(count2-1)-N0))^2)*...
                                cosh(km(mm-4*N0*(count2-1)-N0)*(u(count2)-v(count2-1)));
                            end
                        elseif (mm>4*N0*(count2-1)+2*N0&&mm<4*N0*(count2-1)+3*N0+1)&&nn-4*N0*(count2-1)==mm-4*N0*(count2-1)-2*N0
                            ABCD(nn,mm)=log(a)/2*cosh(kn(nn-4*N0*(count2-1))*(u(count2)-v(count2)));
                        elseif (mm>4*N0*(count2-1)+3*N0&&mm<4*N0*(count2-1)+4*N0+1)&&nn-4*N0*(count2-1)==mm-4*N0*(count2-1)-3*N0
                            ABCD(nn,mm)=log(a)/2;
                        else
                            ABCD(nn,mm)=0;
                        end
                    elseif nn>4*N0*(count2-1)+N0&&nn<4*N0*(count2-1)+2*N0+1
                        if (mm>4*N0*(count2-1)+N0&&mm<4*N0*(count2-1)+2*N0+1)&&mm-4*N0*(count2-1)-N0==nn-4*N0*(count2-1)-N0
                            if count2==1
                            ABCD(nn,mm)=log(a)/2*km(nn-4*N0*(count2-1)-N0)*sinh(km(nn-4*N0*(count2-1)-N0)*(u(count2)-0));
                            else
                            ABCD(nn,mm)=log(a)/2*km(nn-4*N0*(count2-1)-N0)*sinh(km(nn-4*N0*(count2-1)-N0)*(u(count2)-v(count2-1)));
                            end
                        elseif mm>4*N0*(count2-1)+2*N0&&mm<4*N0*(count2-1)+3*N0+1
                              ABCD(nn,mm)=kn(mm-4*N0*(count2-1)-2*N0)*sinh(kn(mm-4*N0*(count2-1)-2*N0)*(u(count2)-v(count2)))*...
                                  (-1)^(mm-4*N0*(count2-1)-2*N0+nn-4*N0*(count2-1)-N0)*kn(mm-4*N0*(count2-1)-2*N0)/((kn(mm-4*N0*(count2-1)-2*N0))^2-(km(nn-4*N0*(count2-1)-N0))^2);
                        else
                            ABCD(nn,mm)=0;
                        end
                    elseif nn>4*N0*(count2-1)+2*N0&&nn<4*N0*(count2-1)+3*N0+1
                        if mm>4*N0*(count2-1)+4*N0&&mm<4*N0*(count2-1)+4*N0+N0+1
                            if count2==N
                             ABCD(nn,mm)=(-1)^(mm-4*N0*(count2-1)-4*N0+nn-4*N0*(count2-1)-2*N0)*kn(nn-4*N0*(count2-1)-2*N0)/((kn(nn-4*N0*(count2-1)-2*N0))^2-(km(mm-4*N0*(count2-1)-4*N0))^2)*...
                                 cosh(km(mm-4*N0*(count2-1)-4*N0)*(v(count2)-2*pi));
                            else
                             ABCD(nn,mm)=(-1)^(mm-4*N0*(count2-1)-4*N0+nn-4*N0*(count2-1)-2*N0)*kn(nn-4*N0*(count2-1)-2*N0)/((kn(nn-4*N0*(count2-1)-2*N0))^2-(km(mm-4*N0*(count2-1)-4*N0))^2)*...
                                 cosh(km(mm-4*N0*(count2-1)-4*N0)*(v(count2)-u(count2+1)));
                            end
                        elseif mm>4*N0*(count2-1)+4*N0+N0&&mm<4*N0*(count2-1)+4*N0+2*N0+1
                            ABCD(nn,mm)=(-1)^(mm-4*N0*(count2-1)-N0-4*N0+nn-4*N0*(count2-1)-2*N0)*kn(nn-4*N0*(count2-1)-2*N0)/((kn(nn-4*N0*(count2-1)-2*N0))^2-(km(mm-4*N0*(count2-1)-N0-4*N0))^2);
                        elseif (mm>4*N0*(count2-1)+2*N0&&mm<4*N0*(count2-1)+3*N0+1)&&mm-4*N0*(count2-1)-2*N0==nn-4*N0*(count2-1)-2*N0
                            ABCD(nn,mm)=log(a)/2;
                        elseif (mm>4*N0*(count2-1)+3*N0&&mm<4*N0*(count2-1)+4*N0+1)&&mm-4*N0*(count2-1)-3*N0==nn-4*N0*(count2-1)-2*N0
                            ABCD(nn,mm)=log(a)/2*cosh(kn(nn-4*N0*(count2-1)-2*N0)*(v(count2)-u(count2)));
                        else
                            ABCD(nn,mm)=0;
                        end
                    elseif nn>4*N0*(count2-1)+3*N0&&nn<4*N0*(count2-1)+4*N0+1
                        if (mm>4*N0*(count2-1)+4*N0&&mm<4*N0*(count2-1)+4*N0+N0+1)&&mm-4*N0*(count2-1)-4*N0==nn-4*N0*(count2-1)-3*N0
                            if count2==N
                            ABCD(nn,mm)=log(a)/2*km(nn-4*N0*(count2-1)-3*N0)*sinh(km(nn-4*N0*(count2-1)-3*N0)*(v(count2)-2*pi));
                            else
                            ABCD(nn,mm)=log(a)/2*km(nn-4*N0*(count2-1)-3*N0)*sinh(km(nn-4*N0*(count2-1)-3*N0)*(v(count2)-u(count2+1)));
                            end
                        elseif mm>4*N0*(count2-1)+3*N0&&mm<4*N0*(count2-1)+4*N0+1
                            ABCD(nn,mm)=kn(mm-4*N0*(count2-1)-3*N0)*sinh(kn(mm-4*N0*(count2-1)-3*N0)*(v(count2)-u(count2)))*...
                                (-1)^(mm-4*N0*(count2-1)-3*N0+nn-4*N0*(count2-1)-3*N0)*kn(mm-4*N0*(count2-1)-3*N0)/((kn(mm-4*N0*(count2-1)-3*N0))^2-(km(nn-4*N0*(count2-1)-3*N0))^2);
                        else
                            ABCD(nn,mm)=0;
                        end
                    end
                end
            end
        end
    end
    
    for nn=4*N0*(N-1)+2*N0+1:1:4*N0*(N-1)+2*N0+2*N0
        if nn<4*N0*(N-1)+2*N0+N0+1
            for mm=4*N0*N+1:1:4*N0*N+2*N0
                if mm<4*N0*N+N0+1
                ABCD(nn,mm)=(-1)^(mm-4*N0*N+nn-4*N0*(N-1)-2*N0)*kn(nn-4*N0*(N-1)-2*N0)/(kn(nn-4*N0*(N-1)-2*N0)^2-(km(mm-4*N0*N)^2))*...
                    cosh(km(mm-4*N0*N)*(v(end)-2*pi));
                else
                ABCD(nn,mm)=(-1)^(mm-4*N0*N-N0+nn-4*N0*(N-1)-2*N0)*kn(nn-4*N0*(N-1)-2*N0)/(kn(nn-4*N0*(N-1)-2*N0)^2-(km(mm-4*N0*N-N0)^2));
                end
            end
        else
            for mm=4*N0*N+1:1:4*N0*N+N0
                if mm-4*N0*N==nn-4*N0*(N-1)-2*N0-N0
                    ABCD(nn,mm)=log(a)/2*km(mm-4*N0*N)*sinh(km(mm-4*N0*N)*(v(N)-2*pi));
                end
            end
        end
    end
    
    for nn=4*N0*N+1:1:4*N0*N+2*N0
        if nn<4*N0*N+N0+1
            for mm=1:1:2*N0
                if nn-4*N0*N==mm
                    ABCD(nn,mm)=cosh(km(mm)*(0-u(1)));
                    ABCD(nn,mm+4*N0*N)=-1;
                elseif nn-4*N0*N==mm-N0
                    ABCD(nn,mm)=1;
                    ABCD(nn,mm+4*N0*N)=-cosh(km(mm-N0)*(2*pi-v(end)));
                end
            end
        else
            for mm=1:1:2*N0
                if nn-4*N0*N-N0==mm
                    ABCD(nn,mm)=sinh(km(mm)*(0-u(1)));
                elseif nn-4*N0*N-N0==mm-N0
                    ABCD(nn,mm+4*N0*N)=-sinh(km(mm-N0)*(2*pi-v(end)));
                end
            end
        end
    end
    
    warning('off','MATLAB:nearlySingularMatrix');
    ABmCDn=ABCD\HH;
    
    % [Core Fix]: Prevent hitting the infinity singularity at the origin during conformal mapping. Fallback by 1e-4!
    keci = linspace(log(a), -1e-4, N_keci);
    
    yitaI = zeros(N_yita, N+1);
    yitaJ = zeros(N_yita, N);
    for nn=1:1:N
        if nn==1
            tempI=linspace(0,u(nn),N_yita);
            tempJ=linspace(u(nn),v(nn),N_yita);
        else
            tempI=linspace(v(nn-1),u(nn),N_yita);
            tempJ=linspace(u(nn),v(nn),N_yita);
        end
        for ii=1:1:N_yita
            yitaI(ii,nn)=tempI(ii);
            yitaJ(ii,nn)=tempJ(ii);
        end
    end
    % [Core Fix]: Retreat the endpoint of \eta to prevent tearing in the final region due to the 2pi singularity!
    yitaI(:,N+1)=linspace(v(end), 2*pi - 1e-4, N_yita); 
    
    KeciI=zeros(N_yita,N_keci,N+1); YitaI=zeros(N_yita,N_keci,N+1);
    KeciJ=zeros(N_yita,N_keci,N);   YitaJ=zeros(N_yita,N_keci,N);
    WIx1=zeros(N_yita,N_keci,N+1);  WIy1=zeros(N_yita,N_keci,N+1);
    WJx1=zeros(N_yita,N_keci,N);    WJy1=zeros(N_yita,N_keci,N);
    
    HIkeci_px1=zeros(N_yita,N_keci,N+1); HIkeci_py1=zeros(N_yita,N_keci,N+1);
    HIyita_px1=zeros(N_yita,N_keci,N+1); HIyita_py1=zeros(N_yita,N_keci,N+1);
    HJkeci_px1=zeros(N_yita,N_keci,N);   HJkeci_py1=zeros(N_yita,N_keci,N);
    HJyita_px1=zeros(N_yita,N_keci,N);   HJyita_py1=zeros(N_yita,N_keci,N);
    
    HHI=zeros(N_yita,N_keci,N+1);   HHJ=zeros(N_yita,N_keci,N);
    pHHI_pkeci1=zeros(N_yita,N_keci,N+1); pHHI_pyita1=zeros(N_yita,N_keci,N+1);
    pHHJ_pkeci1=zeros(N_yita,N_keci,N);   pHHJ_pyita1=zeros(N_yita,N_keci,N);
    
    vI_x=zeros(N_yita,N_keci,N+1); vI_y=zeros(N_yita,N_keci,N+1);
    vJ_x=zeros(N_yita,N_keci,N);   vJ_y=zeros(N_yita,N_keci,N);
    
    for nn=1:1:N
        [KeciI(:,:,nn),YitaI(:,:,nn)]=meshgrid(keci,yitaI(:,nn));
        [KeciJ(:,:,nn),YitaJ(:,:,nn)]=meshgrid(keci,yitaJ(:,nn));
        
        % Directly utilize the pure analytical formula, removing distorted phase patches
        wI = -1i*A.*(1+exp(KeciI(:,:,nn)+YitaI(:,:,nn)*1i))./(1-exp(KeciI(:,:,nn)+YitaI(:,:,nn)*1i));
        wJ = -1i*A.*(1+exp(KeciJ(:,:,nn)+YitaJ(:,:,nn)*1i))./(1-exp(KeciJ(:,:,nn)+YitaJ(:,:,nn)*1i));
        
        WIx1(:,:,nn)=real(wI); WIy1(:,:,nn)=imag(wI);
        WJx1(:,:,nn)=real(wJ); WJy1(:,:,nn)=imag(wJ);
        
        den1 = WIx1(:,:,nn).^2+(A+WIy1(:,:,nn)).^2; 
        den2 = WIx1(:,:,nn).^2+(A-WIy1(:,:,nn)).^2; 
        HIkeci_px1(:,:,nn)=WIx1(:,:,nn)./den1 - WIx1(:,:,nn)./den2;
        HIkeci_py1(:,:,nn)=(WIy1(:,:,nn)+A)./den1 - (WIy1(:,:,nn)-A)./den2;
        HIyita_px1(:,:,nn)=-(A+WIy1(:,:,nn))./den1 + (WIy1(:,:,nn)-A)./den2;
        HIyita_py1(:,:,nn)=WIx1(:,:,nn)./den1 - WIx1(:,:,nn)./den2;
        
        den1J = WJx1(:,:,nn).^2+(A+WJy1(:,:,nn)).^2; 
        den2J = WJx1(:,:,nn).^2+(A-WJy1(:,:,nn)).^2; 
        HJkeci_px1(:,:,nn)=WJx1(:,:,nn)./den1J - WJx1(:,:,nn)./den2J;
        HJkeci_py1(:,:,nn)=(WJy1(:,:,nn)+A)./den1J - (WJy1(:,:,nn)-A)./den2J;
        HJyita_px1(:,:,nn)=-(A+WJy1(:,:,nn))./den1J + (WJy1(:,:,nn)-A)./den2J;
        HJyita_py1(:,:,nn)=WJx1(:,:,nn)./den1J - WJx1(:,:,nn)./den2J;
        
        if nn==1
            for mm=1:1:N0
                HHI(:,:,nn)=HHI(:,:,nn)+(ABmCDn(4*N0*(nn-1)+mm).*cosh(km(mm).*(YitaI(:,:,1)-u(1)))+...
                    ABmCDn(4*N0*(nn-1)+N0+mm).*cosh(km(mm).*(YitaI(:,:,1)-0))).*sin(km(mm).*(KeciI(:,:,1)-0));
                pHHI_pkeci1(:,:,nn)=pHHI_pkeci1(:,:,nn)+km(mm)*(ABmCDn(4*N0*(nn-1)+mm).*cosh(km(mm).*(YitaI(:,:,1)-u(1)))+...
                    ABmCDn(4*N0*(nn-1)+N0+mm).*cosh(km(mm).*(YitaI(:,:,1)-0))).*cos(km(mm).*(KeciI(:,:,1)-0));
                pHHI_pyita1(:,:,nn)=pHHI_pyita1(:,:,nn)+km(mm)*(ABmCDn(4*N0*(nn-1)+mm).*sinh(km(mm).*(YitaI(:,:,1)-u(1)))+...
                    ABmCDn(4*N0*(nn-1)+N0+mm).*sinh(km(mm).*(YitaI(:,:,1)-0))).*sin(km(mm).*(KeciI(:,:,1)-0));
                
                HHJ(:,:,nn)=HHJ(:,:,nn)+(ABmCDn(4*N0*(nn-1)+2*N0+mm).*cosh(kn(mm).*(YitaJ(:,:,nn)-v(nn)))+...
                    ABmCDn(4*N0*(nn-1)+3*N0+mm).*cosh(kn(mm).*(YitaJ(:,:,nn)-u(nn)))).*sin(kn(mm).*KeciJ(:,:,nn));
                pHHJ_pkeci1(:,:,nn)=pHHJ_pkeci1(:,:,nn)+kn(mm).*(ABmCDn(4*N0*(nn-1)+2*N0+mm).*cosh(kn(mm).*(YitaJ(:,:,nn)-v(nn)))+...
                    ABmCDn(4*N0*(nn-1)+3*N0+mm).*cosh(kn(mm).*(YitaJ(:,:,nn)-u(nn)))).*cos(kn(mm).*KeciJ(:,:,nn));
                pHHJ_pyita1(:,:,nn)=pHHJ_pyita1(:,:,nn)+pHHJ_pyita1(:,:,nn)+kn(mm).*(ABmCDn(4*N0*(nn-1)+2*N0+mm).*sinh(kn(mm).*(YitaJ(:,:,nn)-v(nn)))+...
                    ABmCDn(4*N0*(nn-1)+3*N0+mm).*sinh(kn(mm).*(YitaJ(:,:,nn)-u(nn)))).*sin(kn(mm).*KeciJ(:,:,nn));
            end
        else
            for mm=1:1:N0
                HHI(:,:,nn)=HHI(:,:,nn)+(ABmCDn(4*N0*(nn-1)+mm).*cosh(km(mm).*(YitaI(:,:,nn)-u(nn)))+...
                    ABmCDn(4*N0*(nn-1)+N0+mm).*cosh(km(mm).*(YitaI(:,:,nn)-v(nn-1)))).*sin(km(mm).*(KeciI(:,:,nn)-0));
                pHHI_pkeci1(:,:,nn)=pHHI_pkeci1(:,:,nn)+km(mm)*(ABmCDn(4*N0*(nn-1)+mm).*cosh(km(mm).*(YitaI(:,:,nn)-u(nn)))+...
                    ABmCDn(4*N0*(nn-1)+N0+mm).*cosh(km(mm).*(YitaI(:,:,nn)-v(nn-1)))).*cos(km(mm).*(KeciI(:,:,nn)-0));
                pHHI_pyita1(:,:,nn)=pHHI_pyita1(:,:,nn)+km(mm)*(ABmCDn(4*N0*(nn-1)+mm).*sinh(km(mm).*(YitaI(:,:,nn)-u(nn)))+...
                    ABmCDn(4*N0*(nn-1)+N0+mm).*sinh(km(mm).*(YitaI(:,:,nn)-v(nn-1)))).*sin(km(mm).*(KeciI(:,:,nn)-0));
    
                HHJ(:,:,nn)=HHJ(:,:,nn)+(ABmCDn(4*N0*(nn-1)+2*N0+mm).*cosh(kn(mm).*(YitaJ(:,:,nn)-v(nn)))+...
                    ABmCDn(4*N0*(nn-1)+3*N0+mm).*cosh(kn(mm).*(YitaJ(:,:,nn)-u(nn)))).*sin(kn(mm).*KeciJ(:,:,nn));
                pHHJ_pkeci1(:,:,nn)=pHHJ_pkeci1(:,:,nn)+kn(mm).*(ABmCDn(4*N0*(nn-1)+2*N0+mm).*cosh(kn(mm).*(YitaJ(:,:,nn)-v(nn)))+...
                    ABmCDn(4*N0*(nn-1)+3*N0+mm).*cosh(kn(mm).*(YitaJ(:,:,nn)-u(nn)))).*cos(kn(mm).*KeciJ(:,:,nn));
                pHHJ_pyita1(:,:,nn)=pHHJ_pyita1(:,:,nn)+kn(mm).*(ABmCDn(4*N0*(nn-1)+2*N0+mm).*sinh(kn(mm).*(YitaJ(:,:,nn)-v(nn)))+...
                    ABmCDn(4*N0*(nn-1)+3*N0+mm).*sinh(kn(mm).*(YitaJ(:,:,nn)-u(nn)))).*sin(kn(mm).*KeciJ(:,:,nn));
            end
        end
        
        pHHJ_pkeci1(:,:,nn)=(hn(nn)-hw)/log(a)+pHHJ_pkeci1(:,:,nn);
        
        % Unified constant reverse superposition
        HHI(:,:,nn) = HHI(:,:,nn) + G_prime_val .* KeciI(:,:,nn) ./ log(a);
        pHHI_pkeci1(:,:,nn) = pHHI_pkeci1(:,:,nn) + G_prime_val ./ log(a);
        
        for mm=1:1:N0
            vI_x(:,:,nn)=pHHI_pkeci1(:,:,nn).*HIkeci_px1(:,:,nn)+pHHI_pyita1(:,:,nn).*HIyita_px1(:,:,nn);
            vI_y(:,:,nn)=pHHI_pkeci1(:,:,nn).*HIkeci_py1(:,:,nn)+pHHI_pyita1(:,:,nn).*HIyita_py1(:,:,nn);
            vJ_x(:,:,nn)=pHHJ_pkeci1(:,:,nn).*HJkeci_px1(:,:,nn)+pHHJ_pyita1(:,:,nn).*HJyita_px1(:,:,nn);
            vJ_y(:,:,nn)=pHHJ_pkeci1(:,:,nn).*HJkeci_py1(:,:,nn)+pHHJ_pyita1(:,:,nn).*HJyita_py1(:,:,nn);
        end
        
        HHI(:,:,nn)=hw+HHI(:,:,nn);
        HHJ(:,:,nn)=hw+(hn(nn)-hw)./log(a).*KeciJ(:,:,nn)+HHJ(:,:,nn);
    end
    
    [KeciI(:,:,N+1),YitaI(:,:,N+1)]=meshgrid(keci,yitaI(:,N+1));
    wI_last = -1i*A.*(1+exp(KeciI(:,:,N+1)+YitaI(:,:,N+1)*1i))./(1-exp(KeciI(:,:,N+1)+YitaI(:,:,N+1)*1i));
    WIx1(:,:,N+1)=real(wI_last); WIy1(:,:,N+1)=imag(wI_last);
    
    den1 = WIx1(:,:,N+1).^2+(A+WIy1(:,:,N+1)).^2; 
    den2 = WIx1(:,:,N+1).^2+(A-WIy1(:,:,N+1)).^2; 
    HIkeci_px1(:,:,N+1)=WIx1(:,:,N+1)./den1 - WIx1(:,:,N+1)./den2;
    HIkeci_py1(:,:,N+1)=(WIy1(:,:,N+1)+A)./den1 - (WIy1(:,:,N+1)-A)./den2;
    HIyita_px1(:,:,N+1)=-(A+WIy1(:,:,N+1))./den1 + (WIy1(:,:,N+1)-A)./den2;
    HIyita_py1(:,:,N+1)=WIx1(:,:,N+1)./den1 - WIx1(:,:,N+1)./den2;
    
    for mm=1:1:N0
        HHI(:,:,N+1)=HHI(:,:,N+1)+(ABmCDn(4*N0*N+mm).*cosh(km(mm).*(YitaI(:,:,N+1)-2*pi))+...
           ABmCDn(4*N0*N+N0+mm).*cosh(km(mm).*(YitaI(:,:,N+1)-v(N)))).*sin(km(mm).*(KeciI(:,:,N+1)-0));
        pHHI_pkeci1(:,:,N+1)=pHHI_pkeci1(:,:,N+1)+km(mm)*(ABmCDn(4*N0*N+mm).*cosh(km(mm).*(YitaI(:,:,N+1)-2*pi))+...
           ABmCDn(4*N0*N+N0+mm).*cosh(km(mm).*(YitaI(:,:,N+1)-v(N)))).*cos(km(mm).*(KeciI(:,:,N+1)-0));
        pHHI_pyita1(:,:,N+1)=pHHI_pyita1(:,:,N+1)+km(mm)*(ABmCDn(4*N0*N+mm).*sinh(km(mm).*(YitaI(:,:,N+1)-2*pi))+...
           ABmCDn(4*N0*N+N0+mm).*sinh(km(mm).*(YitaI(:,:,N+1)-v(N)))).*sin(km(mm).*(KeciI(:,:,N+1)-0));
    end
    
    HHI(:,:,N+1) = HHI(:,:,N+1) + G_prime_val .* KeciI(:,:,N+1) ./ log(a);
    pHHI_pkeci1(:,:,N+1) = pHHI_pkeci1(:,:,N+1) + G_prime_val ./ log(a);
    
    HHI(:,:,N+1)=hw+HHI(:,:,N+1);
    
    HH_hole = zeros(N_other, 1);
    for nn2=1:1:N_other
        if mod(center_other(nn2,1),2)==1
             HH_hole(nn2)=HHI(center_other(nn2,2),center_other(nn2,3),(center_other(nn2,1)+1)./2);
        else 
             HH_hole(nn2)=HHJ(center_other(nn2,2),center_other(nn2,3),center_other(nn2,1)./2);
        end
    end
    
    vI_x(:,:,N+1)=pHHI_pkeci1(:,:,N+1).*HIkeci_px1(:,:,N+1)+pHHI_pyita1(:,:,N+1).*HIyita_px1(:,:,N+1);
    vI_y(:,:,N+1)=pHHI_pkeci1(:,:,N+1).*HIkeci_py1(:,:,N+1)+pHHI_pyita1(:,:,N+1).*HIyita_py1(:,:,N+1);
    
    N_I = max(1, round(N_yita * 0.133)); 
    N_J = max(1, round(N_yita * 0.20));  

    for nn=1:1:N+1
        if nn>1&&nn<N+1
            for ii=1:1:N_yita
                for jj=1:1:N_keci
                    if ii<N_I||ii==N_I
                        vI_x(ii,jj,nn)=((N_I+1-ii)*vJ_x(N_yita-N_J-1,jj,nn-1)+(N_J+ii-1)*vI_x(N_I+1,jj,nn))/(N_I+N_J);
                        vI_y(ii,jj,nn)=((N_I+1-ii)*vJ_y(N_yita-N_J-1,jj,nn-1)+(N_J+ii-1)*vI_y(N_I+1,jj,nn))/(N_I+N_J);
                    elseif ii>N_yita-N_I-1
                        vI_x(ii,jj,nn)=((N_J+N_yita-ii)*vI_x(N_yita-N_I-1,jj,nn)+(ii-N_yita+N_I)*vJ_x(N_J+1,jj,nn))/(N_I+N_J);
                        vI_y(ii,jj,nn)=((N_J+N_yita-ii)*vI_y(N_yita-N_I-1,jj,nn)+(ii-N_yita+N_I)*vJ_y(N_J+1,jj,nn))/(N_I+N_J);
                    end
                    if ii<N_J||ii==N_J
                        vJ_x(ii,jj,nn)=((N_J+1-ii)*vI_x(N_yita-N_I-1,jj,nn)+(N_I+ii-1)*vJ_x(N_J+1,jj,nn))/(N_I+N_J);
                        vJ_y(ii,jj,nn)=((N_J+1-ii)*vI_y(N_yita-N_I-1,jj,nn)+(N_I+ii-1)*vJ_y(N_J+1,jj,nn))/(N_I+N_J);
                    elseif ii>N_yita-N_J-1
                         vJ_x(ii,jj,nn)=((N_I+N_yita-ii)*vJ_x(N_yita-N_J-1,jj,nn)+(ii-N_yita+N_J)*vI_x(N_I+1,jj,nn+1))/(N_I+N_J);
                         vJ_y(ii,jj,nn)=((N_I+N_yita-ii)*vJ_y(N_yita-N_J-1,jj,nn)+(ii-N_yita+N_J)*vI_y(N_I+1,jj,nn+1))/(N_I+N_J);
                    end
                end
            end
        elseif nn==1
            for ii=1:1:N_yita
                for jj=1:1:N_keci
                    if ii>N_yita-N_I-1
                        vI_x(ii,jj,nn)=((N_J+N_yita-ii)*vI_x(N_yita-N_I-1,jj,nn)+(ii-N_yita+N_I)*vJ_x(N_J+1,jj,nn))/(N_I+N_J);
                        vI_y(ii,jj,nn)=((N_J+N_yita-ii)*vI_y(N_yita-N_I-1,jj,nn)+(ii-N_yita+N_I)*vJ_y(N_J+1,jj,nn))/(N_I+N_J);
                    end
                    if ii<N_J||ii==N_J
                        vJ_x(ii,jj,nn)=((N_J+1-ii)*vI_x(N_yita-N_I-1,jj,nn)+(N_I+ii-1)*vJ_x(N_J+1,jj,nn))/(N_I+N_J);
                        vJ_y(ii,jj,nn)=((N_J+1-ii)*vI_y(N_yita-N_I-1,jj,nn)+(N_I+ii-1)*vJ_y(N_J+1,jj,nn))/(N_I+N_J);
                    elseif ii>N_yita-N_J-1
                         vJ_x(ii,jj,nn)=((N_I+N_yita-ii)*vJ_x(N_yita-N_J-1,jj,nn)+(ii-N_yita+N_J)*vI_x(N_I+1,jj,nn+1))/(N_I+N_J);
                         vJ_y(ii,jj,nn)=((N_I+N_yita-ii)*vJ_y(N_yita-N_J-1,jj,nn)+(ii-N_yita+N_J)*vI_y(N_I+1,jj,nn+1))/(N_I+N_J);
                    end
                end
            end
        elseif nn==N+1
            for ii=1:1:N_yita
                for jj=1:1:N_keci
                    if ii<N_I||ii==N_I
                        vI_x(ii,jj,nn)=((N_I+1-ii)*vJ_x(N_yita-N_J-1,jj,nn-1)+(N_J+ii-1)*vI_x(N_I+1,jj,nn))/(N_I+N_J);
                        vI_y(ii,jj,nn)=((N_I+1-ii)*vJ_y(N_yita-N_J-1,jj,nn-1)+(N_J+ii-1)*vI_y(N_I+1,jj,nn))/(N_I+N_J);
                    end
                end
            end
        end
    end
    
    QQ_chenqi=zeros(N,1);
    for nn=1:1:N
        for mm=1:1:N0
            QQ_chenqi(nn)=QQ_chenqi(nn)+(-ABmCDn(4*N0*(nn-1)+2*N0+mm).*sinh(kn(mm).*(u(nn)-v(nn)))+...
                    ABmCDn(4*N0*(nn-1)+3*N0+mm).*sinh(kn(mm).*(v(nn)-u(nn))))*(-1)^(mm);
        end
        QQ_chenqi(nn)=QQ_chenqi(nn)+(hn(nn)-hw)/log(a)*(v(nn)-u(nn));
    end
end