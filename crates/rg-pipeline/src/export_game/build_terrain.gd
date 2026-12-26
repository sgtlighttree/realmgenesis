@tool
# Open this file in Godot's script editor and choose File > Run (Ctrl+Shift+X).
# It makes landscape.scn in this folder. Written by RealmGenesis.
extends EditorScript


func _run() -> void:
	if not ClassDB.class_exists("Terrain3D"):
		push_error("Terrain3D is missing. Install it from the AssetLib tab, switch it on under Project > Project Settings > Plugins, restart Godot, then run this again.")
		return
	var folder: String = get_script().resource_path.get_base_dir()
	var path: String = load(folder.path_join("terrain_builder.gd")).build(folder, EditorInterface.get_base_control())
	if path != "":
		EditorInterface.get_resource_filesystem().scan()
		EditorInterface.open_scene_from_path(path)
		print("Made ", path)
