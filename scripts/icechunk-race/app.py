"""WSGI app for the race test: one MDV server over the project in MDV_RACE_PROJECT.

Run with gunicorn's gevent worker, as MDV deployments do; several of these over one
project folder are several writers to one repository.
"""

import os

from flask import Flask

from mdvtools.mdvproject import MDVProject
from mdvtools.project_router import ProjectBlueprint
from mdvtools.server import create_app
from mdvtools.server_extension import MDVServerOptions
from mdvtools.websocket import mdv_socketio

project = MDVProject(os.environ["MDV_RACE_PROJECT"])
project.set_editable(True)

app = Flask(__name__)
mdv_socketio(app)
ProjectBlueprint.register_app(app)
create_app(project, MDVServerOptions(app=app, open_browser=False, websocket=False))
