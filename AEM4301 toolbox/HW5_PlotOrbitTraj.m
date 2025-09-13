function [] = HW5_PlotOrbitTraj( RA, w, i, a, e, h, mu, thetas )
    
    %R_per = (h^2/mu)*(1/1+e.*cos(thetas))*[cos(thetas); sin(thetas); zeros(length(thetas),1)];
    %c = cos(thetas);
    %s = sin(thetas);

    c     = @(angle) cos(angle);
    s     = @(angle) sin(angle);
    R_per = h^2/mu*[ c(thetas)./(1+e*c(thetas)); s(thetas)./(1+e*c(thetas)); zeros(1,length(thetas)) ];
    Q     = [ -s(RA)*c(i)*s(w) + c(RA)*c(w)   c(RA)*c(i)*s(w) + s(RA)*c(w)      s(i)*s(w);
              -s(RA)*c(i)*c(w) - c(RA)*s(w)   c(RA)*c(i)*c(w) - s(RA)*s(w)      s(i)*c(w);
                       s(RA)*s(i)                     -c(RA)*s(i)                  c(i)    ];
    R_ECI = Q' * R_per;
    
    Re = 6378;
    image_file = '1024px-Land_ocean_ice_2048.jpg';
    cdata = imread(image_file);
    set(gca, 'NextPlot','add', 'Visible','off'); axis equal; hold on;
    [x,y,z] = ellipsoid(0,0,0,Re,Re,Re);
    globe = surf(x,y,-z,'facecolor','none');
    set(globe,'facecolor','texturemap','CData',cdata);
    
    plot3(R_ECI(1,:), R_ECI(2,:), R_ECI(3,:), 'g'); axis equal, rotate3d on; 

end    
    