// NanoVDB Fp8 level set read directly in WGSL (root tiles -> upper -> lower -> leaf, trilinear). Baseline only.
import * as THREE from 'three/webgpu';
import { storage } from 'three/tsl';
import { wgslTagFn } from 'three-mesh-bvh/webgpu';
export class NanoVDB {

	constructor( buf ) {

		// file: FileHeader (16 B), FileMetaData (176 B), grid name, then the grid buffer
		const dv = new DataView( buf ), g = 16 + 176 + dv.getUint32( 152, true ), type = dv.getUint32( g + 636, true ); if ( type !== 14 ) throw new Error( 'expected an Fp8 grid, got type ' + type );
		const words = new Uint32Array( buf.slice( g, g + ( ( buf.byteLength - g ) >> 2 ) * 4 ) ), root = ( 672 + Number( dv.getBigUint64( g + 672 + 24, true ) ) ) / 4, f = o => dv.getFloat32( g + o, true );
		this.gpuBytes = words.byteLength; this.voxel = f( 296 ); this.background = f( root * 4 + 28 ); const B = storage( new THREE.StorageBufferAttribute( words, 1 ), 'uint', words.length ).toReadOnly(), id = NanoVDB.uid = ( NanoVDB.uid || 0 ) + 1, tiles = dv.getUint32( g + root * 4 + 24, true ), fl = x => { const s = String( x ); return /[.e]/.test( s ) ? s : s + '.0'; };
		// word address of the leaf holding a voxel ( y = 1 ), or of the constant tile value ( y = 0 )
		const find = wgslTagFn/* wgsl */`
			fn nvFind${ String( id ) }( p: vec3i ) -> vec2u {
				let u = vec3u( p ) >> vec3u( 12u ); let key = vec2u( u.z | ( u.y << 21u ), ( u.x << 10u ) | ( u.y >> 11u ) );
				for ( var t = 0u; t < ${ String( tiles ) }u; t ++ ) {
					let a = ${ String( root + 16 ) }u + t * 8u;
					if ( ${ B }[ a ] != key.x || ${ B }[ a + 1u ] != key.y ) { continue; }
					let c = ${ B }[ a + 2u ]; if ( c == 0u ) { return vec2u( a + 5u, 0u ); }
					let up = ${ String( root ) }u + c / 4u; let q = ( vec3u( p ) & vec3u( 4095u ) ) >> vec3u( 7u ); let n = ( q.x << 10u ) | ( q.y << 5u ) | q.z;
					let e = up + 2064u + 2u * n; if ( ( ( ${ B }[ up + 1032u + ( n >> 5u ) ] >> ( n & 31u ) ) & 1u ) == 0u ) { return vec2u( e, 0u ); }
					let lo = up + ${ B }[ e ] / 4u; let r = ( vec3u( p ) & vec3u( 127u ) ) >> vec3u( 3u ); let m = ( r.x << 8u ) | ( r.y << 4u ) | r.z;
					let w = lo + 272u + 2u * m; if ( ( ( ${ B }[ lo + 136u + ( m >> 5u ) ] >> ( m & 31u ) ) & 1u ) == 0u ) { return vec2u( w, 0u ); }
					return vec2u( lo + ${ B }[ w ] / 4u, 1u );
				}
				return vec2u( ${ String( root + 7 ) }u, 0u );
			}`;
		// the leaf is looked up again only when a corner crosses into another leaf
		this.fn = wgslTagFn/* wgsl */`
			fn nvSample${ String( id ) }( p: vec3f ) -> f32 {
				let x = ( p - vec3f( ${ fl( f( 368 ) ) }, ${ fl( f( 372 ) ) }, ${ fl( f( 376 ) ) } ) ) * ${ fl( f( 332 ) ) }; let b = floor( x ); let f = x - b; let i0 = vec3i( b );
				var L = ${ find }( i0 ); var at = i0 >> vec3u( 3u ); var v: array<f32, 8>;
				for ( var c = 0u; c < 8u; c ++ ) {
					let i = i0 + vec3i( vec3u( c & 1u, ( c >> 1u ) & 1u, c >> 2u ) ); let k = i >> vec3u( 3u ); if ( any( k != at ) ) { at = k; L = ${ find }( i ); }
					if ( L.y == 0u ) { v[ c ] = bitcast<f32>( ${ B }[ L.x ] ); continue; }
					let o = vec3u( i ) & vec3u( 7u ); let n = ( o.x << 6u ) | ( o.y << 3u ) | o.z;
					v[ c ] = bitcast<f32>( ${ B }[ L.x + 20u ] ) + bitcast<f32>( ${ B }[ L.x + 21u ] ) * f32( ( ${ B }[ L.x + 24u + ( n >> 2u ) ] >> ( 8u * ( n & 3u ) ) ) & 255u );
				}
				return mix( mix( mix( v[ 0 ], v[ 1 ], f.x ), mix( v[ 2 ], v[ 3 ], f.x ), f.y ), mix( mix( v[ 4 ], v[ 5 ], f.x ), mix( v[ 6 ], v[ 7 ], f.x ), f.y ), f.z );
			}`;

	}

}
