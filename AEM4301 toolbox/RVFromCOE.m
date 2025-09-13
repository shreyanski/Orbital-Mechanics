function [r,v,Q] = RVFromCOE( varargin )

%RVFromCOE  ECI position and velocity from common orbital elements.
%
% Compute position and velocity vectors in the geocentric equatorial frame
% from the common orbital elements
%
% All anges are in radians, all distances in km.
% 
% Alternate usages are shown below. 
%
%   Usage:
%     [r,v] = RVFromCOE( coe )
%     [r,v] = RVFromCOE( coe, mu )
%     [r,v] = RVFromCOE( coe, mu, t )
%     [r,v] = RVFromCOE( a, i, W, w, e, th )
%     [r,v] = RVFromCOE( a, i, W, w, e, th, mu )
%     [r,v] = RVFromCOE( a, i, W, w, e, th, mu, t )
%
%   Required Inputs:
%     a       Semi major axis
%     inc     Inclination
%     W       Right ascension of ascending node
%     w       Argument of perigee
%     e       Eccentricity 
%     th      True anomaly
%         -or-
%     coe     Common orbital element vector, [a,inc,W,w,e,th]
%
%   Optional Inputs:
%     mu      Graviational constant. If not provided or empty, use mu for
%               the Earth, 398600.44
%     t       Time elapsed since this point in the orbit.
%
%   Outputs:
%     r       (3,1)   Position vector in inertial frame
%     v       (3,1)   Velocity vector in inertial frame
%
%
%   Copyright 2014 Joseph Mueller

% DEMO
if( nargin==0 )
  el = [6378*2, pi/4, pi/3, pi/6, .25, pi];
  mu = [];
  Tp = OrbPeriod(el(1));
  t = [0, 1/4, 1/2, 3/4, 1]*Tp;
  [r,v] = RVFromCOE(el,mu,t);
  fig = Plot3DOrbit(el,mu,1);
  hold on
  plot3(r(1,:),r(2,:),r(3,:),'r*')
  return
end

% default values for mu and t
mu = 398600.44;
t = [];

if( nargin>=6 )
  a = varargin{1};
  inc = varargin{2};
  W = varargin{3};
  w = varargin{4};
  e = varargin{5};
  th = varargin{6};
  
  if( nargin>=7 )
    mu = varargin{7};
  end
  
  if( nargin==8 )
    t = varargin{8};
  elseif( nargin>8 )
    error('Too many inputs.')
  end
  
elseif( nargin>=1 && nargin<=3 )
  el = varargin{1};
  [a,inc,W,w,e,th] = OrbitalElements(el);
  
  if( nargin>=2 )
    mu = varargin{2};
  end
  
  if( nargin==3 )
    t = varargin{3};
  end
  
else
  error('Incorrect number of inputs.')
end

if( isempty(mu) )
  mu = 398600.44;
end

if( ~isempty(t) )
  % compute the true anomaly values over the given time values "t"
  thx = TrueAnomFromTime(t,a,e,mu,th);
else
  thx = th;
end

[r,v,Q] = RVFromCOESub( a,inc,W,w,e,thx, mu );

function [r,v,Q] = RVFromCOESub( a,inc,W,w,e,th, mu )

h = sqrt(mu*abs(a*(1-e^2)));

n = length(th);

c = cos(th);
s = sin(th);

% first compute the position and velocity in perifocal frame
rp = h^2/mu*[ c./(1+e*c); s./(1+e*c); zeros(1,n) ];
vp = mu/h*[ -s; e+c; zeros(1,n) ];

Q = GeoEqToPerifocal(inc,W,w);

% transform from the perifocal to Geocentric Equatorial frame
r = Q'*rp;
v = Q'*vp;

