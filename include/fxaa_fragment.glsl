// FXAA shader, GLSL code adapted from:
// http://horde3d.org/wiki/index.php5?title=Shading_Technique_-_FXAA
// Whitepaper describing the technique:
// http://developer.download.nvidia.com/assets/gamedev/files/sdk/11/FXAA_WhitePaper.pdf

uniform sampler2D iTexture;
uniform sampler2D iDepth;
varying vec2 iTexCoord;
uniform float xres, yres;

// The inverse of the texture dimensions along X and Y
vec2 texScale = vec2(1.0 / xres, 1.0 / yres);

void main() {
  // The parameters are hardcoded for now, but could be
  // made into uniforms to control fromt the program.
  const float FXAA_SPAN_MAX = 8.0;
  const float FXAA_REDUCE_MUL = 1.0/8.0;
  const float FXAA_REDUCE_MIN = (1.0/128.0);
  const float FXAA_EDGE_THRESHOLD = (1.0/8.0);
  const float FXAA_EDGE_THRESHOLD_MIN = (1.0/32.0);

  gl_FragDepth = texture2D(iDepth, iTexCoord).x;

  vec3 rgbNW = texture2D(iTexture, iTexCoord.xy + (vec2(-1.0, -1.0) * texScale)).xyz;
  vec3 rgbNE = texture2D(iTexture, iTexCoord.xy + (vec2(+1.0, -1.0) * texScale)).xyz;
  vec3 rgbSW = texture2D(iTexture, iTexCoord.xy + (vec2(-1.0, +1.0) * texScale)).xyz;
  vec3 rgbSE = texture2D(iTexture, iTexCoord.xy + (vec2(+1.0, +1.0) * texScale)).xyz;
  vec4 rgbaM = texture2D(iTexture, iTexCoord.xy);
  vec3 rgbM  = rgbaM.xyz;
  float alpha = rgbaM.a;
  
  vec3 luma = vec3(0.299, 0.587, 0.114);
  float lumaNW = dot(rgbNW, luma);
  float lumaNE = dot(rgbNE, luma);
  float lumaSW = dot(rgbSW, luma);
  float lumaSE = dot(rgbSE, luma);
  float lumaM  = dot( rgbM, luma);
  
  float lumaMin = min(lumaM, min(min(lumaNW, lumaNE), min(lumaSW, lumaSE)));
  float lumaMax = max(lumaM, max(max(lumaNW, lumaNE), max(lumaSW, lumaSE)));

  if ((lumaMax - lumaMin) < max(FXAA_EDGE_THRESHOLD_MIN, lumaMax * FXAA_EDGE_THRESHOLD)) {
    gl_FragColor = rgbaM;
    return;
  }
  
  vec2 dir;
  dir.x = -((lumaNW + lumaNE) - (lumaSW + lumaSE));
  dir.y =  ((lumaNW + lumaSW) - (lumaNE + lumaSE));
  
  float dirReduce = max((lumaNW + lumaNE + lumaSW + lumaSE) * (0.25 * FXAA_REDUCE_MUL), FXAA_REDUCE_MIN);
    
  float rcpDirMin = 1.0/(min(abs(dir.x), abs(dir.y)) + dirReduce);
  
  dir = min(vec2(FXAA_SPAN_MAX,  FXAA_SPAN_MAX), 
        max(vec2(-FXAA_SPAN_MAX, -FXAA_SPAN_MAX), dir * rcpDirMin)) * texScale;
    
  vec3 rgbA = (1.0/2.0) * (
      texture2D(iTexture, iTexCoord.xy + dir * (1.0/3.0 - 0.5)).xyz +
      texture2D(iTexture, iTexCoord.xy + dir * (2.0/3.0 - 0.5)).xyz);
  vec3 rgbB = rgbA * (1.0/2.0) + (1.0/4.0) * (
      texture2D(iTexture, iTexCoord.xy + dir * (0.0/3.0 - 0.5)).xyz +
      texture2D(iTexture, iTexCoord.xy + dir * (3.0/3.0 - 0.5)).xyz);
  float lumaB = dot(rgbB, luma);

  if((lumaB < lumaMin) || (lumaB > lumaMax)){
    gl_FragColor = vec4(rgbA, alpha);
  } else {
    gl_FragColor = vec4(rgbB, alpha);
  }
}
