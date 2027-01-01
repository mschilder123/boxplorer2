// Mandelbox shader by Rrrola
// Original formula by Tglad
// - http://www.fractalforums.com/3d-fractal-generation/amazing-fractal

#ifndef _FAKE_GLSL_

#define DECLARE_DE(x)
#define DECLARE_COLORING(x)
#define INOUT(a,b) inout a b

#if defined(ST_OCULUS)
#ifdef d
#undef d
#endif
#define d de_combo
#endif

// distance estimator func
#ifndef d
#define d de_mandelbox // PKlein,combi,menger,mandelbox,ssponge
#endif

// surface coloring func
#ifndef c
#define c c_mandelbox  // PKlein,menger
#endif

#include "setup.inc"
#line 27

// Colors. Can be negative or >1 for interestiong effects.
#endif  // _FAKE_GLSL_

uniform bool julia;
#define JuliaVector par[1]

#define MB_SCALE par[0].y  // {min=-3 max=3 step=.001}
#define MB_MINRAD2 par[0].x  // {min=0 max=5 step=.001}

uniform float iLightPower;
uniform vec3 iLightPos;
uniform vec3 iLightDir;

#define DIST_MULTIPLIER par[8].z  // {min=.01 max=2.0 step=.01}
#define MAX_DIST 10.0

// Interactive parameters.
uniform vec3 par[10];

uniform float min_dist;           // Distance at which raymarching stops.
uniform float ao_eps;             // Base distance at which ambient occlusion is estimated.
uniform float ao_strength;   // {min=0 max=1 step=.01}     // Strength of ambient occlusion.
uniform float glow_strength; // {min=0 max=1 step=.01}     // How much glow is applied after max_steps.
uniform float dist_to_color;      // How is background mixed with the surface color after max_steps.

uniform int iters;  // Number of fractal iterations. {min=0 max=500 step=1}
uniform int color_iters;  // Number of fractal iterations for coloring. {min=0 max=500 step=1}
uniform int max_steps;  // Maximum raymarching steps. {min=0 max=1000 step=1}

vec3 backgroundColor = vec3(0.07, 0.06, 0.16),
#if 1
  surfaceColor1 = vec3(0.95, 0.64, 0.1),
  surfaceColor2 = vec3(0.89, 0.95, 0.75),
  surfaceColor3 = vec3(0.55, 0.06, 0.03),
#else
  surfaceColor1 = vec3(0.95, 0.04, 0.1),
  surfaceColor2 = vec3(0.09, 0.95, 0.75),
  surfaceColor3 = vec3(0.05, 0.06, 0.93),
#endif
  specularColor = vec3(1.0, 0.8, 0.4) * 4.0,
  glowColor = vec3(0.03, 0.4, 0.4),
  aoColor = vec3(0, 0, 0);

float minRad2;
vec4 scale;
float absScalem1;
float absScalePow1mIters;
mat3 rotationMatrix;
#if defined(ST_OCULUS)
vec3 cylCenter;
vec3 cylAxis;
float cylHalfLen;
float cylRad;
#endif

void init() {
#define rotationVector par[3]
#define rotationAngle par[4].x  // { min=-5 max=5 step=.01}

  // compute couple of constants.
  minRad2 = clamp(MB_MINRAD2, 1.0e-9, 1.0);
  scale = vec4(MB_SCALE, MB_SCALE, MB_SCALE, abs(MB_SCALE)) / minRad2;
  absScalem1 = abs(MB_SCALE - 1.0);
  absScalePow1mIters = pow(abs(MB_SCALE), float(1 - iters)); 
  
  if (rotationAngle != 0.0) {
    float csat = cos(rotationAngle);
    float ssat = sin(rotationAngle);
    float usat = 1.0 - csat;
    vec3 u = normalize(rotationVector);
    rotationMatrix = mat3(
      u.x*u.x*usat + csat,     u.x*u.y*usat - u.z*ssat, u.x*u.z*usat + u.y*ssat,
      u.y*u.x*usat + u.z*ssat, u.y*u.y*usat + csat,     u.y*u.z*usat - u.x*ssat,
      u.z*u.x*usat - u.y*ssat, u.z*u.y*usat + u.x*ssat, u.z*u.z*usat + csat
      );
  }
#if defined(ST_OCULUS)
  float s = abs(speed);
  float dirLen = length(iLightDir);
  cylAxis = (dirLen > 1.0e-9) ? (iLightDir / dirLen) : vec3(0.0, 0.0, 1.0);
  cylCenter = iLightPos - (1.05 * s) * iLightDir;
  cylHalfLen = 0.95 * s * dirLen;
  cylRad = 1.5 * s;
#endif
}

#define JL par[0].z // {min=0 max=1 step=1}
float de_mandelbox(vec3 pos) {
  vec4 p = vec4(pos,1.0);  // p.w is the distance estimate
  vec4 P0;
  if (julia) P0 = vec4(JuliaVector, JL); else P0 = p;
  if (rotationAngle == 0.0) {
    for (int i = 0; i < iters; i++) {
      p.xyz = clamp(p.xyz, -1.0, 1.0) * 2.0 - p.xyz;
      float r2 = dot(p.xyz, p.xyz);
      if (r2 > 1.0e6) break;
      p *= clamp(minRad2 / r2, minRad2, 1.0);
      p = p * scale + P0;
    }
  } else {
    for (int i = 0; i < iters; i++) {
      p.xyz = rotationMatrix * p.xyz;
      p.xyz = clamp(p.xyz, -1.0, 1.0) * 2.0 - p.xyz;
      float r2 = dot(p.xyz, p.xyz);
      if (r2 > 1.0e6) break;
      p *= clamp(minRad2 / r2, minRad2, 1.0);
      p = p * scale + P0;
    }
  }
#if 1
  return ((length(p.xyz) - absScalem1) / p.w - absScalePow1mIters) * DIST_MULTIPLIER;
#else
  return length(p.xyz) / p.w;
#endif
}
DECLARE_DE(de_mandelbox)

#if defined(ST_OCULUS)
// Precomputed-frame capped cylinder SDF for the VR left-hand torch.
float sdLightCylinder(vec3 p)
{
  vec3 pc = p - cylCenter;
  float tc = dot(pc, cylAxis);
  vec2 q = vec2(length(pc - tc * cylAxis) - cylRad, abs(tc) - cylHalfLen);
  return min(max(q.x, q.y), 0.0) + length(max(q, 0.0));
}

float sdSphere( vec3 p, float r )
{
  return length(p) - r;
}

float de_combo(vec3 pos) {
  float d_mbox = de_mandelbox(pos);
  float d_light = sdLightCylinder(pos);
#if 0 // void sphere around center eye, clips nearby stuff.
  float d_near = sdSphere(pos - eye, 20.0 * abs(speed));
  return max(min(d_mbox, d_light), -d_near);
#else
  return min(d_mbox, d_light);
#endif
}
#endif  // ST_OCULUS

// Compute the color at `pos`.
vec3 c_mandelbox(vec3 pos, float D) {
  vec3 p = pos;
  vec3 P0;
  if (julia) P0 = JuliaVector; else P0 = p;
  float trap = 1.0;
  if (rotationAngle == 0.0) {
    for (int i = 0; i < color_iters; i++) {
      p = clamp(p, -1.0, 1.0) * 2.0 - p;
      float r2 = dot(p, p);
      p *= clamp(minRad2 / r2, minRad2, 1.0);
      p = p * scale.xyz + P0;
      trap = min(trap, r2);
    }
  } else {
    for (int i = 0; i < color_iters; i++) {
      p = rotationMatrix * p;
      p = clamp(p, -1.0, 1.0) * 2.0 - p;
      float r2 = dot(p, p);
      p *= clamp(minRad2 / r2, minRad2, 1.0);
      p = p * scale.xyz + P0;
      trap = min(trap, r2);
    }
  }
  // c.x: log final distance (fractional iteration count)
  // c.y: spherical orbit trap at (0,0,0)
  vec2 c = clamp(vec2( 0.33*log(dot(p,p))-1.0, sqrt(trap)), 0.0, 1.0);
  return mix(mix(surfaceColor1, surfaceColor2, c.y), surfaceColor3, c.x);
}
DECLARE_COLORING(c_mandelbox)

float normal_eps = 0.000001;

// Compute the normal at `pos`.
// `d_pos` is the previously computed distance at `pos` (for forward differences).
vec3 normal(vec3 pos, float d_pos, float side) {
  vec2 Eps = vec2(0, max(normal_eps, abs(d_pos)));
#if 0
  return normalize(vec3(
    -side*d(pos-Eps.yxx)+side*d(pos+Eps.yxx),
    -side*d(pos-Eps.xyx)+side*d(pos+Eps.xyx),
    -side*d(pos-Eps.xxy)+side*d(pos+Eps.xxy)
  ));
#else
  // Eiffie's denormal
  vec3 dn = vec3(side*d(pos-Eps.yxx),side*d(pos-Eps.xyx),side*d(pos-Eps.xxy));
  vec3 dp = vec3(side*d(pos+Eps.yxx),side*d(pos+Eps.xyx),side*d(pos+Eps.xxy));
  return (dp-dn)/(length(dp-vec3(d_pos))+length(vec3(d_pos)-dn));
#endif
}

// Blinn-Phong shading model with rim lighting (diffuse light bleeding to the other side).
// `normal`, `view` and `light` should be normalized.
vec3 blinn_phong(vec3 normal, vec3 view, vec3 light, vec3 diffuseColor) {
  vec3 halfLV = normalize(light + view);
  float spe = pow(max( dot(normal, halfLV), 0.0 ), 32.0);
  float dif = dot(normal, light) * 0.5 + 0.75;
  return dif*diffuseColor + spe*specularColor;
}

// FAKE Ambient occlusion approximation.
// uses current distance estimate as first dist. the size of AO is independent from distance from eye
float ambient_occlusion(vec3 p, vec3 n, float DistAtp, float side, float m_dist) {
  float ao_ed=ao_eps;
  float ao = 1.0, w = ao_strength/ao_ed;
  float dist = 2.0 * ao_ed;

  for (int i=0; i<5; i++) {
    float D = side * d(p + n*dist);
    ao -= (dist-abs(D)) * w;
    w *= 0.5;
    dist = dist*2.0 - ao_ed;  // 2,3,5,9,17
  }
  return clamp(ao, 0.0, 1.0);
}

// Interleaved Gradient Noise (fast blue-noise-like dithering, no trig).
float ign(vec2 p) {
  return fract(52.9829189 * fract(dot(p, vec2(0.06711056, 0.00583715))));
}

void main() {
  vec3 eye_in, dp; 

  if (!setup_ray(eye, dir, eye_in, dp)) return;

  init();

  float m_zoom = zoom * 0.5 / (xres * detail * detail);

  vec3 p = eye_in;
#ifdef ST_CONE_PASS
  float D = d(p);
  float side = (D < 0.0) ? -1.0 : 1.0;
  float totalD = 0.0;
  float effSteps = 0.0;
  float cone_r = cone_k + m_zoom * 4.0;
  float cone_inv = 1.0 / (1.0 + cone_r);
  for (int steps = 0; steps < max_steps; steps++) {
    D = side * d(p + totalD * dp);
    float stepD = (D - totalD * cone_r) * cone_inv;
    // Stop once cone margin consumes >75% of D to avoid Zeno-creeping steps
    // that waste cone iterations and inflate glow step counts.
    if (stepD <= D * 0.25) break;
    effSteps += stepD / max(D, 1.0e-9);
    totalD += stepD;
    if (totalD > MAX_DIST) break;
  }
  gl_FragColor = vec4(totalD, effSteps, side, 0.0);
#else
  float noise = ign(gl_FragCoord.xy + vec2(fract(time) * 100.0));

  float D;
  float side;
  float totalD;
  float coneSteps = 0.0;
  if (cone_k > 0.0) {
    vec3 coneData = texture2D(iCone, gl_FragCoord.xy / vec2(xres, yres)).xyz;
    totalD = coneData.x;
    coneSteps = coneData.y;
    side = (coneData.z < 0.0) ? -1.0 : 1.0;
    D = MAX_DIST;
  } else {
    D = d(p);
    side = sign(D);
    totalD = side * noise * D;   // Randomize first step.
  }

  // Intersect the view ray with the Mandelbox using raymarching
  // (with conservative Keinert over-relaxation).
  float m_dist = m_zoom * totalD * 4.0;
  int steps = 0;
  if (totalD < MAX_DIST) {
    float omega = 1.25;
    float prevD = 0.0;
    float stepLen = 0.0;
    for (; steps < max_steps; steps++) {
      D = side * d(p + totalD * dp);
      if (omega > 1.0 && stepLen > 0.0 && (D + prevD) < stepLen) {
        // Over-relaxed step left a gap between safe spheres; roll back to
        // the previous safe boundary and fall back to standard sphere tracing.
        totalD -= stepLen - prevD;
        D = prevD;
        omega = 1.0;
        prevD = 0.0;
        stepLen = 0.0;
        m_dist = m_zoom * totalD * 4.0;
        continue;
      }
#if 0
      if (D < 0) {
#if 1
        write_pixel(dir, 10.0, vec3(1.0));
        return;
#endif
      }
#endif
      float next_m_dist = m_zoom * (totalD + D) * 4.0;
      if (D < next_m_dist) {
        totalD += D;
        m_dist = next_m_dist;
        break;
      }

      prevD = D;
      stepLen = D * omega;
      totalD += stepLen;
      m_dist = m_zoom * totalD * 4.0;

      if (totalD > MAX_DIST) break;
      //m_dist = m_zoom * pow(1.0 + totalD, 2);
    }
  }

#if 1
  // If we got a hit, find desired distance to surface.
  // Likely our hit was lot closer than m_dist; make it approx. m_dist.
  // (reduces banding on smooth surfaces)
  if (D < m_dist) {
    for (int i = 0; i < 3; ++i) {
      totalD += D - m_dist;
      m_dist =  m_zoom * totalD * 4.0;
      //m_dist = m_zoom * pow(1.0 + totalD, 2);
      D = side * d(p + totalD * dp);
    }
  }
#endif

  p += totalD * dp;

  // Color the surface with Blinn-Phong shading, ambient occlusion and glow.
  vec3 col = backgroundColor;

  // We've got a hit or we're not sure.
  if (totalD < MAX_DIST) {
    vec3 n = normal(p, D, side);
    // get material color at estimated surface location, thus add m_dist * dp
    col = c(p + m_dist * dp, totalD);

    if (iLightPower < 0.1) {
      col = blinn_phong(n, -dp,
                        //normalize(eye_in+vec3(0,1,0)+dp),
                        normalize(iLightPos - p),
                        col);

      col = mix(aoColor, col, ambient_occlusion(p, n, abs(D), side, m_dist));

#if 1
      // drop off intensity per distance (equivalent to dividing HSV value)
      float d1 = 1.0 + totalD;
      col /= clamp(d1 * d1 * d1, 1.0, 8.0);
#endif

    } else {
      // light things up
      // carry a headlamp, up a bit from eyes, proportional to speed (i.e. ipd).
#if 0
      vec4 light_offset = gl_ModelViewMatrix * vec4(0, abs(speed) * 4.0, 0, 0);
      vec3 light_pos = eye + light_offset;
#else
      vec3 light_pos = iLightPos;
#endif
      // trace back from p to light to determine shadow.
      vec3 tolight = light_pos - p;
      float lightDist = length(tolight);
      tolight /= max(lightDist, 1.0e-9);
      float shadow = iLightPower;
#if 0
      // drop off light
      float ld = lightDist / abs(speed);  // scaled distance to light
      shadow *= clamp(10.0 / ld, 0.2, 1.0);
#endif

      if (dot(iLightDir, -tolight) > 0.87758256) {  // cos(0.5) ~= 60 degree light cone from flashlight
        float t = m_dist;
        float ph = 1e20;
        for (int i = 0; i < max_steps; ++i) {
          float h = max(side*d(p + t * tolight), 0.0);
          if (h < .5 * m_dist) { // hit something
            shadow = .1;
            break;
          }

#if 0
          // soft shadow (lots of banding with our fractal sdf..)
          const float w = .01;
          float y = h*h/(2.0*ph);
          float d = sqrt(h*h-y*y);
          shadow = min(shadow, d/(w*max(0.0,t-y)));

          if (shadow < .1) {
            // dark enough
            break;
          }

          ph = h;
#endif

          t += h;
          if (t > lightDist - 2.0 * m_dist) {
            // reached light
            break;
          }
        }
      } else {
        shadow = .1;
      }

      col = shadow * blinn_phong(n, -dp, tolight, col);
      col = mix(aoColor, col, ambient_occlusion(p, n, abs(D), side, m_dist));
    }

    // We've gone through all steps, but we haven't hit anything.
    // Mix in the background color.
    if (D > m_dist) {
      col = mix(col,
                backgroundColor,
                clamp(log(D/m_dist) * dist_to_color, 0.0, 1.0));
    }
  } else {
    // Record a miss as zFar; might be interpreted by effect shaders.
    totalD = 65535.0*abs(speed);
  }

  // Glow is based on the number of steps.
  col = mix(col,
            glowColor,
            min(float(steps) + coneSteps + noise, float(max_steps)) / float(max_steps) * glow_strength);

  write_pixel(dir, totalD, sqrt(detail) * col);
#endif
}
