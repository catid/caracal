export const Profile: Readonly<{FAR:0;GRID:1;ARRAY16:2;M1:3;M3:4}>;
export const Model: Readonly<{PINHOLE:0;BROWN_CONRADY:1;KANNALA_BRANDT:2}>;
export interface Camera { fx:number;fy:number;cx:number;cy:number;model?:number;
  k1?:number;k2?:number;k3?:number;k4?:number;p1?:number;p2?:number }
export interface Point {obj_x:number; obj_y:number; img_x:number; img_y:number}
export interface Options {points?:boolean; prior?:Detection; readout_time_s?:number;
  ang_vel_rad_s?:number[];lin_vel_m_s?:number[];sigma_px?:number;offset_x_px?:number;offset_y_px?:number;
  profile?:number;side_m?:number;camera?:Camera;capacity?:number;
  backend?:number;flags?:number;stride?:number}
export interface Detection {profile:number;points?:Point[];pose_ambiguity:number;pose_cov:number[];covariance_valid:boolean;
  id:number;pose_valid:boolean;mirrored:boolean;inverted:boolean;
  tier:number;corners:number[];rotation:number[];translation:number[];reproj_err_px:number;confidence:number}
export interface Caracal {
  readonly backend:number;
  render(profile:number,id:number,pixels?:number,quiet?:number):Uint8Array;
  detect(gray:Uint8Array,width:number,height:number,options?:Options):Detection[];
}
export function createCaracal(binary:BufferSource):Promise<Caracal>;
