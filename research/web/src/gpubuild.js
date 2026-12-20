// Mesh -> adaptive brickmap on the client: three-mesh-bvh answers the distance queries on the GPU, the octree is refined level by level.
// Same split rule as native/feature.cpp (without feature bricks): keep a brick only if its parent's interpolation is off by more than tol + alpha |phi|.
import * as THREE from 'three/webgpu';
import { Fn, instanceIndex, storage, uvec3, vec3 } from 'three/tsl';
import { DRACOLoader } from 'three/addons/loaders/DRACOLoader.js';
import { NONE, pack } from './bsdf.js';
import { meshDistance } from './bvh.js';

let draco;
export async function loadDraco( url ) {

	if ( ! draco ) { draco = new DRACOLoader(); draco.setDecoderPath( new URL( './draco/', location.href ).href ); }
	const buf = await ( await fetch( url ) ).arrayBuffer(), bytes = buf.byteLength, t = performance.now(), g = await new Promise( ( ok, no ) => draco.parse( buf, ok, no ) ), P = g.attributes.position.array, X = g.index.array, keep = [];
	// quantisation can flatten slivers; a zero-area triangle makes the distance NaN
	for ( let i = 0; i < X.length; i += 3 ) { const a = 3 * X[ i ], b = 3 * X[ i + 1 ], c = 3 * X[ i + 2 ], ux = P[ b ] - P[ a ], uy = P[ b + 1 ] - P[ a + 1 ], uz = P[ b + 2 ] - P[ a + 2 ], vx = P[ c ] - P[ a ], vy = P[ c + 1 ] - P[ a + 1 ], vz = P[ c + 2 ] - P[ a + 2 ]; if ( Math.hypot( uy * vz - uz * vy, uz * vx - ux * vz, ux * vy - uy * vx ) > 1e-12 * ( ux * ux + uy * uy + uz * uz + vx * vx + vy * vy + vz * vz ) ) keep.push( X[ i ], X[ i + 1 ], X[ i + 2 ] ); }
	const o = new THREE.BufferGeometry(); o.setAttribute( 'position', new THREE.BufferAttribute( new Float32Array( P ), 3 ) ); o.setIndex( new THREE.BufferAttribute( new Uint32Array( keep ), 1 ) ); o.userData = { bytes, dracoMs: performance.now() - t }; return o;

}

const BATCH = 2048;
export async function buildBricks( renderer, geometry, { N = 256, tol = 1e-4, alpha = .02 } = {} ) {

	const t0 = performance.now(), m = await meshDistance( geometry ), t1 = performance.now(); geometry.computeBoundingBox(); const bb = geometry.boundingBox, ext = bb.getSize( new THREE.Vector3() ), D = ext.length(), L = Math.round( Math.log2( N / 16 ) ), long = Math.max( ext.x, ext.y, ext.z ) * 1.12, h0 = long / 16, pad = long * .06 / 1.12;
	const nb = [ ext.x, ext.y, ext.z ].map( e => Math.max( 1, Math.ceil( ( e + 2 * pad ) / ( 8 * h0 ) - 1e-6 ) ) ), mid = bb.getCenter( new THREE.Vector3() ).toArray(), org = mid.map( ( c, a ) => c - nb[ a ] * 4 * h0 );
	const at = []; for ( let l = 0; l <= L; l ++ ) at.push( new Int32Array( ( nb[ 0 ] * nb[ 1 ] * nb[ 2 ] ) << 3 * l ).fill( - 1 ) ); const lin = ( l, i, j, k ) => ( k * ( nb[ 1 ] << l ) + j ) * ( nb[ 0 ] << l ) + i;
	const ba = new THREE.StorageBufferAttribute( new Float32Array( 4 * BATCH ), 4 ), oa = new THREE.StorageBufferAttribute( new Float32Array( BATCH * 729 + 64 ), 1 ), Bk = storage( ba, 'vec4', BATCH ).toReadOnly(), O = storage( oa, 'float', BATCH * 729 + 64 );
	const kernel = Fn( () => { const s = instanceIndex, b = Bk.element( s.div( 729 ) ).toVar(), r = s.mod( 729 ), g = vec3( uvec3( r.mod( 9 ), r.div( 9 ).mod( 9 ), r.div( 81 ) ) ); O.element( s ).assign( m.ray( b.xyz.add( g.mul( b.w ) ) ) ); } )().computeKernel( [ 64 ] );
	const lv = [], I = [], J = [], K = [], par = [], blocks = []; let n = 0, evals = 0, gpu = 0; const T = tol * D;
	const keepBrick = ( l, i, j, k, p, data ) => { lv.push( l ); I.push( i ); J.push( j ); K.push( k ); par.push( p ); blocks.push( data ); at[ l ][ lin( l, i, j, k ) ] = n; return n ++; };
	let front = []; for ( let k = 0; k < nb[ 2 ]; k ++ ) for ( let j = 0; j < nb[ 1 ]; j ++ ) for ( let i = 0; i < nb[ 0 ]; i ++ ) front.push( [ i, j, k, - 1, 0 ] );
	for ( let l = 0; l <= L && front.length; l ++ ) {

		const h = h0 / ( 1 << l ), next = [];
		for ( let s = 0; s < front.length; s += BATCH ) {

			const c = front.slice( s, s + BATCH ); for ( let q = 0; q < c.length; q ++ ) ba.array.set( [ org[ 0 ] + 8 * h * c[ q ][ 0 ], org[ 1 ] + 8 * h * c[ q ][ 1 ], org[ 2 ] + 8 * h * c[ q ][ 2 ], h ], 4 * q ); ba.needsUpdate = true;
			const g0 = performance.now(); renderer.compute( kernel, [ Math.ceil( c.length * 729 / 64 ), 1, 1 ] ); const V = new Float32Array( await renderer.getArrayBufferAsync( oa ) ); gpu += performance.now() - g0; evals += c.length * 729;
			for ( let q = 0; q < c.length; q ++ ) {

				const [ i, j, k, p, o ] = c[ q ], v0 = q * 729; let keep = p < 0;
				if ( ! keep ) { const P = blocks[ p ], ox = ( o & 1 ) * 4, oy = ( o >> 1 & 1 ) * 4, oz = ( o >> 2 ) * 4; for ( let z = 0, w = v0; z < 9 && ! keep; z ++ ) for ( let y = 0; y < 9 && ! keep; y ++ ) { const a0 = ( oz + ( z >> 1 ) ) * 81 + ( oy + ( y >> 1 ) ) * 9 + ox, dy = ( y & 1 ) * 9, dz = ( z & 1 ) * 81; for ( let x = 0; x < 9; x ++, w ++ ) { const a = a0 + ( x >> 1 ), dx = x & 1, e = .125 * ( P[ a ] + P[ a + dx ] + P[ a + dy ] + P[ a + dx + dy ] + P[ a + dz ] + P[ a + dx + dz ] + P[ a + dy + dz ] + P[ a + dx + dy + dz ] ) - V[ w ]; if ( Math.abs( e ) > T + alpha * Math.abs( V[ w ] ) ) { keep = true; break; } } } }
				if ( keep ) { const id = keepBrick( l, i, j, k, p, V.slice( v0, v0 + 729 ) ); if ( l < L ) for ( let d = 0; d < 8; d ++ ) next.push( [ 2 * i + ( d & 1 ), 2 * j + ( d >> 1 & 1 ), 2 * k + ( d >> 2 ), id, d ] ); }

			}

		}
		front = next;

	}
	const t2 = performance.now(), vox = new Float32Array( n * 729 ), ref = new Uint32Array( 3 * n ).fill( NONE ); for ( let q = 0; q < n; q ++ ) { vox.set( blocks[ q ], q * 729 ); ref[ 3 * q ] = q; }
	const H = { name: 'built', org, h0, nb, levels: L, diag: D, nodes: n }, out = pack( { H, N: n, level: Uint8Array.from( lv ), I, J, K, op: new Uint8Array( n ), ref, cs: new Float32Array( 4 * n ), prims: new Float32Array( 12 ), vox, nv: n, at, lin } ); m.data.dispose(); const t3 = performance.now();
	return { ...out, bytes: geometry.userData.bytes, evals, times: { draco: geometry.userData.dracoMs, bvh: t1 - t0, refine: t2 - t1, gpu, pack: t3 - t2, total: geometry.userData.dracoMs + t3 - t0 } };

}
