// three-mesh-bvh baseline: signed distance to the triangle mesh on the GPU.
import * as THREE from 'three/webgpu';
import { MeshBVH, SAH } from 'three-mesh-bvh';
import { BVHComputeData, wgslTagFn, pointQueryResultStruct, rayStruct, rayIntersectionResultStruct } from 'three-mesh-bvh/webgpu';
export async function loadMesh( url ) {

	const b = await ( await fetch( url ) ).arrayBuffer(), h = new Uint32Array( b, 0, 2 ), g = new THREE.BufferGeometry(); g.setAttribute( 'position', new THREE.BufferAttribute( new Float32Array( b, 8, 3 * h[ 0 ] ), 3 ) ); g.setIndex( new THREE.BufferAttribute( new Uint32Array( b, 8 + 12 * h[ 0 ], 3 * h[ 1 ] ), 1 ) );
	g.userData.bytes = b.byteLength; return g;

}
export async function meshDistance( g ) {

	const t = performance.now(); g.boundsTree = new MeshBVH( g, { strategy: SAH } ); const buildMs = performance.now() - t, data = new BVHComputeData( g ); await data.update(); const id = String( meshDistance.uid = ( meshDistance.uid || 0 ) + 1 );
	// sign from the side of the closest triangle: one traversal, wrong where the closest point is on an edge or vertex
	const side = wgslTagFn/* wgsl */`fn bvhSide${ id }( p: vec3f ) -> f32 { var r: ${ pointQueryResultStruct }; let h = ${ data.fns.closestPointToPoint }( p, &r ); return sqrt( r.distanceSq ) * select( 1.0, - 1.0, r.side < 0.0 ); }`;
	// sign from the first surface a ray hits (how the library's own SDF example does it): two traversals
	const ray = wgslTagFn/* wgsl */`fn bvhRay${ id }( p: vec3f ) -> f32 { var r: ${ pointQueryResultStruct }; let h = ${ data.fns.closestPointToPoint }( p, &r ); var q: ${ rayStruct }; q.origin = p; q.direction = normalize( vec3f( 0.61, 0.53, 0.59 ) ); var s: ${ rayIntersectionResultStruct }; let k = ${ data.fns.raycastFirstHit }( q, &s ); return sqrt( r.distanceSq ) * select( 1.0, - 1.0, k && s.side < 0.0 ); }`;
	const gpuBytes = [ 'nodes', 'geometry' ].reduce( ( a, k ) => a + ( data.storage[ k ]?.value?.array?.byteLength || data.storage[ k ]?.node?.value?.array?.byteLength || 0 ), 0 );
	return { side, ray, data, buildMs, gpuBytes };

}
