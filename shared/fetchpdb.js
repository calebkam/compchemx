/* Download a PDB entry by ID in the browser. Only the 4-character ID is sent.
   Tries RCSB first, then PDBe. Both allow cross-origin requests from web pages. */
(function (root) {
  async function get(url) { const r = await fetch(url); if (!r.ok) throw new Error('HTTP ' + r.status); const t = await r.text(); if (!/^(ATOM  |HETATM)/m.test(t)) throw new Error('no coordinates in the reply'); return t; }
  async function pdb(id) {
    id = String(id || '').trim().toLowerCase();
    if (!/^[0-9][a-z0-9]{3}$/.test(id)) throw new Error('A PDB ID is 4 characters, for example 1IEP.');
    const urls = ['https://files.rcsb.org/download/' + id + '.pdb', 'https://www.ebi.ac.uk/pdbe/entry-files/download/pdb' + id + '.ent'], errs = [];
    for (const u of urls) { try { return await get(u); } catch (e) { errs.push(new URL(u).host + ': ' + e.message); } }
    throw new Error('Could not download ' + id.toUpperCase() + ' (' + errs.join('; ') + '). Very large entries have no PDB-format file. Paste the text or open a saved file instead.');
  }
  root.CCXFetch = { pdb };
})(typeof window !== 'undefined' ? window : globalThis);
