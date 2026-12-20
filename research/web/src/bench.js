// GPU point queries: brickmap vs three-mesh-bvh vs NanoVDB on the same points, checked against exact BRep distances.
import * as THREE from 'three/webgpu';
import { Fn, instanceIndex, storage, vec3 } from 'three/tsl';
import { decodeBSDF } from './bsdf.js';
import { SDFMap } from './sdf.js';
import { loadMesh, meshDistance } from './bvh.js';
import { loadDraco, buildBricks } from './gpubuild.js';
import { NanoVDB } from './nvdb.js';

const A = './assets/', out = document.getElementById( 'o' ), N = 1 << 20, get = async u => { const r = await fetch( u ); if ( ! r.ok ) throw new Error( u + ' ' + r.status ); return r.arrayBuffer(); };
const adapter = await navigator.gpu.requestAdapter( { powerPreference: 'high-performance' } ), renderer = new THREE.WebGPURenderer( { requiredLimits: { maxStorageBufferBindingSize: adapter.limits.maxStorageBufferBindingSize, maxBufferSize: adapter.limits.maxBufferSize } } ); await renderer.init(); const device = renderer.backend.device;
window.gpuErrors = []; const guard = () => { if ( gpuErrors.length ) throw new Error( 'GPU validation: ' + gpuErrors[ 0 ] ); }; device.addEventListener( 'uncapturederror', e => gpuErrors.push( e.error.message.slice( 0, 1500 ) ) ); window.adapterInfo = adapter.info.vendor + ' ' + adapter.info.architecture;

// median over 9 batches of submitting the same dispatch `count` times and waiting for the queue to drain
async function time( node, count ) { for ( let i = 0; i < 3; i ++ ) renderer.compute( node ); await device.queue.onSubmittedWorkDone(); const t = []; for ( let k = 0; k < 9; k ++ ) { const t0 = performance.now(); for ( let i = 0; i < count; i ++ ) renderer.compute( node ); await device.queue.onSubmittedWorkDone(); t.push( ( performance.now() - t0 ) / count ); } return t.sort( ( a, b ) => a - b )[ 4 ]; }
function errors( d, ref, D, lo, hi ) { const e = new Float64Array( hi - lo ); let s = 0, q = 0, bad = 0, nan = 0; for ( let i = lo; i < hi; i ++ ) { if ( Number.isNaN( d[ i ] ) ) { nan ++; continue; } const x = e[ i - lo ] = Math.abs( d[ i ] - ref[ 4 * i + 3 ] ) / D; s += x; q += x * x; if ( ( d[ i ] < 0 ) !== ( ref[ 4 * i + 3 ] < 0 ) ) bad ++; } e.sort(); const n = hi - lo - nan; return { nan, mean: s / n, rms: Math.sqrt( q / n ), p99: e[ nan + Math.floor( .99 * n ) ], max: e[ e.length - 1 ], sign: bad / n }; }

export async function run( part, { res = [ 256 ], force, which = [ 'ours', 'bvh', 'nvdb' ] } = {} ) {

	const R = { part }, ref = new Float32Array( await get( `${ A }${ part }.ref` ) ), n0 = ref.length / 4, half = n0 / 2, buf = {}, attrs = [];
	for ( const r of res ) buf[ r ] = await get( `${ A }${ part }.${ r }.bsdf` );
	const H = new DataView( buf[ res[ 0 ] ] ), J = JSON.parse( new TextDecoder().decode( new Uint8Array( buf[ res[ 0 ] ], 12, H.getUint32( 8, true ) ) ) ), D = J.diag, size = J.nb.map( n => n * 8 * J.h0 );
	// random: the reference points tiled to 2^20 (first n0 are checked). grid: a 128 x 128 x 64 lattice over the domain, coherent like meshing or slicing
	const pr = new Float32Array( 4 * N ), pg = new Float32Array( 4 * N ); for ( let i = 0; i < N; i ++ ) { const j = 4 * ( i % n0 ), k = 4 * i; pr[ k ] = ref[ j ]; pr[ k + 1 ] = ref[ j + 1 ]; pr[ k + 2 ] = ref[ j + 2 ]; pg[ k ] = J.org[ 0 ] + size[ 0 ] * ( ( i & 127 ) + .5 ) / 128; pg[ k + 1 ] = J.org[ 1 ] + size[ 1 ] * ( ( i >> 7 & 127 ) + .5 ) / 128; pg[ k + 2 ] = J.org[ 2 ] + size[ 2 ] * ( ( i >> 14 ) + .5 ) / 64; }
	const ro = a => { const b = new THREE.StorageBufferAttribute( a, 4 ); return storage( b, 'vec4', N ).toReadOnly(); }, PR = ro( pr ), PG = ro( pg ), oa = new THREE.StorageBufferAttribute( new Float32Array( N ), 1 ), O = storage( oa, 'float', N );
	const go = async ( tag, fn, count, info = {} ) => {

		const mk = P => Fn( () => { O.element( instanceIndex ).assign( fn()( P.element( instanceIndex ).xyz ) ); } )().compute( N, [ 64 ] ), g = mk( PG ), r = mk( PR ), tg = await time( g, count ), tr = await time( r, count ), d = new Float32Array( await renderer.getArrayBufferAsync( oa ) ); guard();
		R[ tag ] = { ...info, randomMqps: N / tr / 1e3, gridMqps: N / tg / 1e3, vol: errors( d, ref, D, 0, half ), band: errors( d, ref, D, half, n0 ) };

	};
	if ( which.includes( 'ours' ) ) for ( const r of res ) { const dec = await decodeBSDF( buf[ r ], { force } ), map = new SDFMap( dec ), o = vec3( ...dec.header.org ); await go( 'ours' + r, () => { const f = map.fns(); return p => f.distance( p.sub( o ) ); }, 200, { bytes: buf[ r ].byteLength, times: dec.times, via: dec.via, gpuBytes: map.gpuBytes } ); map.dispose(); }
	if ( which.includes( 'built' ) ) for ( const [ r, tol ] of [ [ 256, 1e-4 ], [ 512, 5e-5 ] ] ) { const g = await loadDraco( `${ A }${ part }.drc` ), dec = await buildBricks( renderer, g, { N: r, tol } ), map = new SDFMap( dec ), o = vec3( ...dec.header.org ); await go( 'built' + r, () => { const f = map.fns(); return p => f.distance( p.sub( o ) ); }, 200, { bytes: dec.bytes, times: dec.times, evals: dec.evals, nodes: dec.header.nodes, tris: g.index.count / 3, gpuBytes: map.gpuBytes } ); map.dispose(); }
	if ( which.includes( 'bvh' ) ) { const g = await loadMesh( `${ A }${ part }.mesh` ), m = await meshDistance( g ), I = { bytes: g.userData.bytes, tris: g.index.count / 3, buildMs: m.buildMs, gpuBytes: m.gpuBytes }; await go( 'bvhSide', () => m.side, 10, I ); await go( 'bvhRay', () => m.ray, 10, I ); m.data.dispose(); }
	if ( which.includes( 'nvdb' ) ) { const v = new NanoVDB( await get( `${ A }${ part }.nvdb` ) ); await go( 'nvdb', () => v.fn, 100, { gpuBytes: v.gpuBytes } ); }
	return R;

}
window.run = run; out.textContent = 'ready on ' + adapterInfo; window.ready = true;
