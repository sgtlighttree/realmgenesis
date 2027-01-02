@tool
# Builds a Terrain3D landscape from the files in this folder and saves it as a scene.
# Written by RealmGenesis for Godot 4 with Terrain3D 1.1 (https://terrain3d.readthedocs.io).
# You don't run this file: run build_terrain.gd.
extends RefCounted


## `folder`: where terrain.json is, as "res://...". `parent`: any node inside a scene; the terrain
## hangs there while it is being made. Returns the path of the new scene.
static func build(folder: String, parent: Node) -> String:
	var info: Dictionary = JSON.parse_string(FileAccess.get_file_as_string(folder.path_join("terrain.json")))
	var points := int(info.points)

	var root := Node3D.new()
	root.name = "Landscape"
	var terrain := Terrain3D.new()
	terrain.name = "Terrain"
	var data := folder.path_join("data")
	_empty(data)
	terrain.assets = _textures(info.layers, data)
	root.add_child(terrain)
	parent.add_child(root)
	# Terrain3D has its data only now that it is in a scene.
	terrain.data_directory = data
	terrain.change_region_size(int(info.region_points))
	terrain.vertex_spacing = float(info.spacing_m)
	# No endless plain around the landscape.
	terrain.material.world_background = Terrain3DMaterial.NONE

	var maps: Array[Image] = []
	maps.resize(Terrain3DRegion.TYPE_MAX)
	var span := Vector2(info.lowest_m, info.highest_m)
	maps[Terrain3DRegion.TYPE_HEIGHT] = Terrain3DUtil.load_image(folder.path_join("heights.r16"), ResourceLoader.CACHE_MODE_IGNORE, span, Vector2i(points, points))
	# Which textures lie where: numbers of 32 bits that Terrain3D keeps in a picture of floats.
	maps[Terrain3DRegion.TYPE_CONTROL] = Image.create_from_data(points, points, false, Image.FORMAT_RF, FileAccess.get_file_as_bytes(folder.path_join("control.bin")))
	maps[Terrain3DRegion.TYPE_COLOR] = Image.load_from_file(ProjectSettings.globalize_path(folder.path_join("color.png")))
	# North is -Z, the middle of the landscape is at 0, 0.
	var corner := -0.5 * points * float(info.spacing_m)
	terrain.data.import_images(maps, Vector3(corner, 0.0, corner), 0.0, 1.0)
	terrain.data.save_directory(data)

	# The first point lies on the corner of the terrain, but the sea and the lakes are made around the middle.
	var water := GLTFDocument.new()
	var state := GLTFState.new()
	if water.append_from_file(ProjectSettings.globalize_path(folder.path_join("water.glb")), state) == OK and state.get_nodes().size() > 0:
		var sheet := water.generate_scene(state)
		sheet.name = "Water"
		sheet.position = Vector3(-0.5, 0.0, -0.5) * float(info.spacing_m)
		root.add_child(sheet)

	var sun := DirectionalLight3D.new()
	sun.name = "Sun"
	sun.rotation_degrees = Vector3(-35.0, 45.0, 0.0)
	sun.shadow_enabled = true
	root.add_child(sun)
	var air := WorldEnvironment.new()
	air.name = "Sky"
	air.environment = Environment.new()
	air.environment.background_mode = Environment.BG_SKY
	air.environment.sky = Sky.new()
	air.environment.sky.sky_material = ProceduralSkyMaterial.new()
	root.add_child(air)
	var camera := Camera3D.new()
	camera.name = "Camera"
	var wide := float(info.width_m)
	camera.far = 3.0 * wide
	camera.position = Vector3(0.0, 0.16 * wide, 0.56 * wide)
	camera.rotation_degrees = Vector3(-20.0, 0.0, 0.0)
	root.add_child(camera)
	terrain.set_camera(camera)

	_belongs_to(root, root)
	var scene := PackedScene.new()
	scene.pack(root)
	var path := folder.path_join("landscape.scn")
	var error := ResourceSaver.save(scene, path)
	parent.remove_child(root)
	root.free()
	if error != OK:
		push_error("Can't save %s: %s" % [path, error_string(error)])
		return ""
	return path


## Makes the folder, or removes what an earlier run has left there.
static func _empty(data: String) -> void:
	DirAccess.make_dir_recursive_absolute(ProjectSettings.globalize_path(data))
	for file in DirAccess.get_files_at(data):
		if file.begins_with("terrain3d") and file.ends_with(".res"):
			DirAccess.remove_absolute(ProjectSettings.globalize_path(data.path_join(file)))


## One plain white texture for each kind of ground, so that color.png shows as it is. Give them real
## textures later: the kinds keep their places.
static func _textures(layers: Array, data: String) -> Terrain3DAssets:
	var white := Image.create(64, 64, true, Image.FORMAT_RGBA8)
	white.fill(Color.WHITE)
	# Flat, and dull (the roughness is in alpha).
	var flat := Image.create(64, 64, true, Image.FORMAT_RGBA8)
	flat.fill(Color(0.5, 0.5, 1.0, 1.0))
	var albedo := _saved(ImageTexture.create_from_image(white), data.path_join("white.res"))
	var normal := _saved(ImageTexture.create_from_image(flat), data.path_join("flat.res"))
	var assets := Terrain3DAssets.new()
	for k in layers.size():
		var kind := Terrain3DTextureAsset.new()
		kind.name = layers[k].name
		kind.albedo_texture = albedo
		kind.normal_texture = normal
		assets.set_texture_asset(k, kind)
	return _saved(assets, data.path_join("textures.tres"))


## Terrain3D wants its textures as files of their own.
static func _saved(what: Resource, path: String) -> Resource:
	ResourceSaver.save(what, path)
	what.take_over_path(path)
	return what


## Only nodes that belong to the root are saved with it.
static func _belongs_to(node: Node, root: Node) -> void:
	for child in node.get_children():
		child.owner = root
		_belongs_to(child, root)
