import { decodeBSDF } from './bsdf.js';
onmessage = async ( { data: { id, url, force } } ) => {

	try {

		const t0 = performance.now(), buf = await ( await fetch( url, { cache: 'no-cache' } ) ).arrayBuffer(), fetchMs = performance.now() - t0, bytes = buf.byteLength, r = await decodeBSDF( buf, { force } ); r.bytes = bytes; r.times.fetch = fetchMs;
		postMessage( { id, r }, [ r.index.buffer, r.nodesU.buffer, r.nodesF.buffer, r.prims.buffer, r.atlas.buffer ] );

	} catch ( e ) { postMessage( { id, error: String( e.stack || e ) } ); }

};
