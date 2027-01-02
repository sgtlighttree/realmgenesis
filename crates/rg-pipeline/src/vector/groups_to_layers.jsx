// Adobe Illustrator script: turns the groups of a map SVG from RealmGenesis into layers.
//
// Illustrator opens every SVG as one "Layer 1" with a group per map layer. Open the SVG, then
// run File > Scripts > Other Script... and pick this file. Undo works as for any other edit.
//
// NOT TESTED in Illustrator yet (written from Adobe's scripting reference).

(function () {
    if (app.documents.length === 0) {
        alert("Open the map SVG first.");
        return;
    }
    var doc = app.activeDocument;
    var old = doc.layers[0];
    var groups = [];
    for (var i = 0; i < old.groupItems.length; i++) {
        // `groupItems` also lists groups inside groups; only the outer ones are map layers.
        if (old.groupItems[i].parent === old) {
            groups.push(old.groupItems[i]);
        }
    }
    // From the bottom up: every new layer goes on top of the ones before it.
    for (var g = groups.length - 1; g >= 0; g--) {
        var layer = doc.layers.add();
        layer.name = groups[g].name;
        while (groups[g].pageItems.length > 0) {
            groups[g].pageItems[groups[g].pageItems.length - 1].move(layer, ElementPlacement.PLACEATBEGINNING);
        }
    }
    if (old.pageItems.length === 0) {
        old.remove();
    }
})();
