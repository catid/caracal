export const Profile = Object.freeze({FAR:0, GRID:1, ARRAY16:2, M1:3, M3:4});
export const Model = Object.freeze({PINHOLE:0, BROWN_CONRADY:1, KANNALA_BRANDT:2});

// Each instance owns one growable arena. No malloc, imports or JS callbacks.
export async function createCaracal(binary) {
  const {instance} = await WebAssembly.instantiate(binary, {});
  const e = instance.exports;
  if (e.caracal_abi_version() !== 1) throw Error('incompatible Caracal ABI');
  const config = Number(e.__heap_base.value), ws = config + 320;
  const count = ws + 8, out = count + 8, resultSize = 4192;
  function memory(end) {
    const pages = Math.ceil((end - e.memory.buffer.byteLength) / 65536);
    if (pages > 0) e.memory.grow(pages);
    return new DataView(e.memory.buffer);
  }
  function integer(n, min, max) {
    if (!Number.isInteger(n) || n < min || n > max) throw RangeError('invalid size or selector');
    return n;
  }
  function check(status) {
    if (status) throw RangeError('Caracal status ' + status);
  }
  return {
    backend: e.caracal_active_backend(0),
    render(profile, id, pixels=512, quiet=0.125) {
      integer(pixels,16,16384);
      const length = pixels*pixels;
      const v = memory(out+length);
      e.caracal_render_options_init(config);
      v.setUint32(config+8,integer(profile,0,4),true);
      v.setUint32(config+12,integer(id,0,4095),true);
      v.setUint32(config+16,pixels,true);
      v.setFloat64(config+40,quiet,true);
      check(e.caracal_render_gray(config,out,pixels,length));
      return new Uint8Array(v.buffer,out,length).slice();
    },
    detect(gray, width, height, options={}) {
      integer(width,32,16384); integer(height,32,16384);
      const {profile=0, side_m=0.1, camera={}, capacity=1, backend=0,
             flags=44|(capacity>1?16:0),stride=width} = options;
      integer(stride,width,2147483647); integer(capacity,1,65536);
      const length = (height-1)*stride+width;
      const bytes = e.caracal_workspace_size(width,height);
      if (!(gray instanceof Uint8Array) || gray.length < length || length>2147483647 || bytes<=0)
        throw RangeError('invalid frame');
      const src=out+capacity*resultSize, scratch=src+length;
      const points=Math.ceil((scratch+bytes)/8)*8;
      const v=memory(points+(options.points?7573*32:0));
      e.caracal_config_init(config);
      v.setUint32(config+8,integer(profile,0,4),true);
      v.setUint32(config+12,integer(backend,0,5),true);
      v.setUint32(config+16,integer(flags,0,127),true);
      v.setFloat64(config+24,side_m,true);
      v.setUint32(config+48,integer(camera.model??0,0,2),true);
      ['fx','fy','cx','cy','k1','k2','k3','k4','p1','p2'].forEach((key,i)=>{
        if (camera[key] !== undefined) v.setFloat64(config+56+i*8,camera[key],true);
      });
      function set(k,z) { v.setFloat64(config+k,z??0,true); }
      if(options.prior){
        v.setInt32(config+136,1,true);
        for(let j=0;j<9;j++)set(144+8*j,options.prior.rotation[j]);
        for(let j=0;j<3;j++)set(216+8*j,options.prior.translation[j]);
      }
      set(240,options.readout_time_s);
      for(let j=0;j<3;j++){set(248+8*j,options.ang_vel_rad_s?.[j]);set(272+8*j,options.lin_vel_m_s?.[j]);}
      set(296,options.sigma_px);set(304,options.offset_x_px);set(312,options.offset_y_px);
      for(let i=0;i<capacity;i++) e.caracal_detection_init(out+i*resultSize);
      v.setUint32(ws,scratch,true);v.setUint32(ws+4,bytes,true);
      new Uint8Array(v.buffer,src,length).set(gray.subarray(0,length));
      check(e.caracal_detect(config,ws,src,width,height,stride,out,capacity,count));
      return Array.from({length:v.getInt32(count,true)},(_,i)=>{
        const p=out+i*resultSize;
        const field=k=>v.getInt32(p+k,true);
        const values=(k,n)=>Array.from({length:n},(_,j)=>v.getFloat64(p+k+j*8,true));
        let measured;
        if(options.points){
          check(e.caracal_extract_points(config,ws,src,width,height,stride,p,points,7573,count));
          measured=Array.from({length:v.getInt32(count,true)},(_,j)=>{
            const [obj_x,obj_y,img_x,img_y]=values(points-p+32*j,4);
            return {obj_x,obj_y,img_x,img_y};
          });
        }
        return {profile:field(4124),points:measured,pose_ambiguity:v.getFloat64(p+3824,true),
                pose_cov:values(3832,36),covariance_valid:!!field(4120),id:field(8),pose_valid:!!field(12),mirrored:!!field(16),inverted:!!field(20),
                tier:field(24),corners:values(32,8),rotation:values(96,9),translation:values(168,3),
                reproj_err_px:v.getFloat64(p+192,true),confidence:v.getFloat64(p+200,true)};
      });
    }
  };
}
