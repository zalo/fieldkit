import * as THREE from 'three/webgpu';
import { float, normalView, vec2, vec3 } from 'three/tsl';
import { OrbitControls } from 'three/addons/controls/OrbitControls.js';
import { toCreasedNormals } from 'three/addons/utils/BufferGeometryUtils.js';
import { SDFMap } from './sdf.js';
import { NanoVDB } from './nvdb.js';
import { loadMesh } from './bvh.js';
import { loadDraco, buildBricks } from './gpubuild.js';
import { U, raymarchMaterial } from './raymarch.js';

const $ = id => document.getElementById( id ), A = './assets/', msg = s => { $( 'msg' ).textContent = s; }, kb = b => b >= 1e6 ? ( b / 1048576 ).toFixed( 1 ) + ' MB' : ( b / 1024 ).toFixed( 0 ) + ' KB';
if ( ! navigator.gpu ) { msg( 'This viewer needs WebGPU, which this browser does not offer.' ); throw new Error( 'no WebGPU' ); }
const L = ( await navigator.gpu.requestAdapter() ).limits, renderer = new THREE.WebGPURenderer( { antialias: false, requiredLimits: { maxStorageBufferBindingSize: L.maxStorageBufferBindingSize, maxBufferSize: L.maxBufferSize } } ); await renderer.init();
window.gpuErrors = []; renderer.backend.device.addEventListener( 'uncapturederror', e => { gpuErrors.push( e.error.message.slice( 0, 1500 ) ); msg( 'GPU error: ' + e.error.message.slice( 0, 160 ) ); } );
renderer.setPixelRatio( Math.min( devicePixelRatio, 2 ) ); document.body.prepend( renderer.domElement ); const scene = new THREE.Scene(); scene.background = new THREE.Color( 0x14171a );
const camera = new THREE.PerspectiveCamera( 32, 1, .1, 1e5 ); camera.up.set( 0, 0, 1 ); const controls = new OrbitControls( camera, renderer.domElement ); controls.enableDamping = false;
scene.add( new THREE.HemisphereLight( 0xaab8cc, 0x3a3636, 2.2 ) ); const sun = new THREE.DirectionalLight( 0xffffff, 2.6 ); sun.position.set( .45, - .6, .85 ); scene.add( sun );

const worker = new Worker( new URL( './decode.worker.js', import.meta.url ), { type: 'module' } ), wait = new Map(); let uid = 0; worker.onmessage = ( { data } ) => { const w = wait.get( data.id ); wait.delete( data.id ); data.error ? w[ 1 ]( new Error( data.error ) ) : w[ 0 ]( data.r ); };
worker.onerror = e => { for ( const w of wait.values() ) w[ 1 ]( new Error( e.message || 'decoder failed' ) ); wait.clear(); };
const decode = url => new Promise( ( ...w ) => { wait.set( ++ uid, w ); worker.postMessage( { id: uid, url: new URL( url, location.href ).href } ); } );
const stats = await fetch( A + 'stats.json' ).then( r => r.json() ).catch( () => ( {} ) );

let cur = null, dirty = true, D = 1, dim = new THREE.Vector3( 1, 1, 1 ), token = 0, framed = '';
const invalidate = () => { dirty = true; }; controls.addEventListener( 'change', invalidate );
function resize() { renderer.setSize( innerWidth, innerHeight ); camera.aspect = innerWidth / innerHeight; camera.updateProjectionMatrix(); invalidate(); } addEventListener( 'resize', resize ); resize();
function apply() {

	const v = id => Number( $( id ).value ), pc = x => x / 100 * D; U.offset.value = pc( v( 'offset' ) ); U.shell.value = pc( v( 'shell' ) ); U.infill.value = v( 'infill' ); U.cell.value = D * .055; U.mode.value = v( 'mode' ); U.iso.value = D / 80;
	const k = v( 'axis' ), c = v( 'cut' ); U.cutN.value.set( k === 0 ? 1 : 0, k === 1 ? 1 : 0, k === 2 ? 1 : 0 ); if ( k === 1 ) U.cutN.value.y = - 1; U.cutC.value = c >= 1 ? 1e9 : k === 1 ? - dim.y * ( 1 - c ) : dim.getComponent( k ) * c;
	for ( const [ id, s ] of [ [ 'offset', v( 'offset' ).toFixed( 2 ) + '%' ], [ 'shell', v( 'shell' ) ? v( 'shell' ).toFixed( 2 ) + '%' : 'off' ], [ 'infill', v( 'infill' ) ? v( 'infill' ).toFixed( 2 ) : 'off' ], [ 'cut', c >= 1 ? 'off' : ( c * 100 ).toFixed( 0 ) + '%' ] ] ) $( id ).nextElementSibling.textContent = s;
	for ( const id of [ 'offset', 'shell', 'infill', 'cut', 'axis', 'mode' ] ) $( id ).disabled = $( 'src' ).value === 'mesh'; invalidate();

}
function table( el, rows, head ) { el.replaceChildren( ...[ head, ...rows ].filter( Boolean ).map( ( r, i ) => { const tr = document.createElement( 'tr' ); if ( r.on ) tr.className = 'on'; for ( const c of r.c || r ) { const td = document.createElement( head && i === 0 ? 'th' : 'td' ); td.textContent = c; tr.append( td ); } return tr; } ) ); }

async function load( part, src ) {

	const my = ++ token; msg( 'Loading ' + part.replaceAll( '_', ' ' ) ); const t0 = performance.now(); let node, info, map, res = src === '128' || src === '512' ? src : '256', ref = src === 'built' ? null : await decode( `${ A }${ part }.${ res }.bsdf` ); if ( my !== token ) return;
	if ( src === 'built' ) { const b = await buildBricks( renderer, await loadDraco( `${ A }${ part }.drc` ), { N: 512, tol: 5e-5 } ); if ( my !== token ) return; ref = b; }
	const H = ref.header; D = H.diag; dim = new THREE.Vector3( ...H.nb ).multiplyScalar( 8 * H.h0 ); const org = new THREE.Vector3( ...H.org );
	if ( src === 'mesh' ) {

		const g = await loadMesh( `${ A }${ part }.mesh` ); node = new THREE.Mesh( toCreasedNormals( g, .5 ), new THREE.MeshStandardNodeMaterial( { color: 0x9aa0a6, roughness: .5, metalness: .1, side: THREE.DoubleSide } ) ); node.position.copy( org ).addScaledVector( dim, .5 ).negate(); info = [ [ 'Triangles', ( g.index.count / 3 ).toLocaleString() ], [ 'File, uncompressed', kb( g.userData.bytes ) ] ];

	} else {

		let sample; if ( src === 'nvdb' ) { const v = new NanoVDB( await ( await fetch( `${ A }${ part }.nvdb` ) ).arrayBuffer() ), o = vec3( ...org.toArray() ); sample = p => vec2( v.fn( p.add( o ) ), float( v.voxel ) ); info = [ [ 'GPU memory', kb( v.gpuBytes ) ] ]; } else { map = new SDFMap( ref ); sample = map.fns().sample; const T = ref.times; info = [ [ 'File', kb( ref.bytes ) ], ...( src === 'built' ? [ [ 'Draco + BVH', ( T.draco + T.bvh ).toFixed( 0 ) + ' ms' ], [ 'Build bricks', ( T.refine + T.pack ).toFixed( 0 ) + ' ms' ] ] : [ [ 'JXL decode', T.jxl.toFixed( 0 ) + ' ms (' + ref.via + ')' ], [ 'Rebuild bricks', T.reconstruct.toFixed( 0 ) + ' ms' ] ] ), [ 'GPU memory', kb( map.gpuBytes ) ], [ 'Bricks', H.nodes.toLocaleString() ] ]; }
		node = new THREE.Mesh( new THREE.BoxGeometry( dim.x, dim.y, dim.z ), raymarchMaterial( sample, dim ) ); U.h0.value = H.h0;

	}
	if ( my !== token ) return; if ( cur ) { scene.remove( cur.node ); cur.node.geometry.dispose(); cur.node.material.dispose(); cur.map?.dispose(); } cur = { node, map, part, src }; scene.add( node );
	if ( framed !== part ) { framed = part; const r = D * .5 / Math.sin( THREE.MathUtils.degToRad( camera.fov / 2 ) ) * ( innerWidth < innerHeight ? 1.7 : 1.02 ); controls.target.set( 0, 0, 0 ); camera.position.set( .62, - 1, .62 ).normalize().multiplyScalar( r ); camera.near = D * .005; camera.far = D * 20; camera.updateProjectionMatrix(); controls.update(); }
	apply(); await frame(); table( $( 'info' ), [ ...info, [ 'Ready after', ( performance.now() - t0 ).toFixed( 0 ) + ' ms' ] ] );
	table( $( 'cmp' ), ( stats[ part ] || [] ).map( r => ( { on: r.src === src, c: [ r.name, kb( r.bytes ), r.rms === undefined ? 'exact' : r.rms.toExponential( 1 ) ] } ) ), [ 'Encoding', 'Size', 'RMS / D' ] ); msg( '' );

}
async function frame() { dirty = false; const px = innerHeight * renderer.getPixelRatio(); U.pix.value = 2 * Math.tan( THREE.MathUtils.degToRad( camera.fov / 2 ) ) / px; await renderer.renderAsync( scene, camera ); }
renderer.setAnimationLoop( () => { if ( dirty && cur ) frame(); } );
// average GPU-complete frame time over n frames of an orbit
window.measure = async ( n = 60 ) => { const q = renderer.backend.device.queue, p = camera.position.clone(); await frame(); await q.onSubmittedWorkDone(); const t = performance.now(); for ( let i = 0; i < n; i ++ ) { camera.position.copy( p ).applyAxisAngle( camera.up, i / n * Math.PI * 2 ); camera.lookAt( controls.target ); camera.updateMatrixWorld(); await frame(); await q.onSubmittedWorkDone(); } const ms = ( performance.now() - t ) / n; camera.position.copy( p ); controls.update(); invalidate(); return ms; };
window.viewer = { load: async ( p, s, set = {} ) => { $( 'part' ).value = p; $( 'src' ).value = s; for ( const k in set ) $( k ).value = set[ k ]; await load( p, s ); }, camera, controls, frame, U };

const parts = await ( await fetch( A + 'parts.json' ) ).json(); let grp, cat; for ( const p of parts ) { if ( p.category !== cat ) { cat = p.category; grp = document.createElement( 'optgroup' ); grp.label = cat; $( 'part' ).append( grp ); } const o = document.createElement( 'option' ); o.value = p.name; o.textContent = p.name.replaceAll( '_', ' ' ); grp.append( o ); }
const go = () => load( $( 'part' ).value, $( 'src' ).value ).then( () => { history.replaceState( 0, '', '#' + $( 'part' ).value + ',' + $( 'src' ).value ); }, e => { console.error( e ); msg( String( e.message ).slice( 0, 200 ) ); } );
for ( const id of [ 'part', 'src' ] ) $( id ).addEventListener( 'change', go ); for ( const id of [ 'mode', 'offset', 'shell', 'infill', 'cut', 'axis' ] ) $( id ).addEventListener( 'input', apply );
const h = location.hash.slice( 1 ).split( ',' ); if ( parts.some( p => p.name === h[ 0 ] ) ) $( 'part' ).value = h[ 0 ]; if ( h[ 1 ] ) $( 'src' ).value = h[ 1 ]; await go(); window.ready = true;
