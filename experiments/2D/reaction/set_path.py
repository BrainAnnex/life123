"""
By importing this module, two functions, defined in this file, get executed:
    1. add_project_root_to_syspath()
            The Life123 project's root folder gets added to sys.path
    2. configure_ipynbname_proxy_bypass()
            It makes notebook-name discovery, thru calls to ipynbname.name(), work on MyBinder

A copy of this file should be present in every notebook folder
other than the Life123 project's root folder.

This module is useful in two circumstances:

1. When JupyterLab isn't started with an option that adds the
   project's root folder to sys.path (as done, for example,
   in the "quick.bat" script in Life123's root folder).

2. When running notebooks on MyBinder that use ipynbname.name()
   to discover their own filename.

The second functionality requires configuration of urllib's
proxy bypass for communication with the Jupyter server.


Note that there's no harm in using this module under all circumstances,
even if the project's root folder is already present in sys.path.

Adding the project's root folder to sys.path permits
the use of absolute paths in import of modules into notebooks.

USAGE:
------
Insert the following line at the top of your notebooks that reside in the
same folder as this set_path.py file:

import set_path      # Importing this module will add the project's home directory to sys.path
"""


import sys
import pathlib


def add_project_root_to_syspath(verbose: bool = True) -> None:
    """
    Locate the Life123 project root and add it to sys.path.

    The root is identified by the presence of both:
        - pyproject.toml
        - the life123 package directory

    NOTE: running this function might not be necessary any more,
          now that the environment.yml file contains,
          for the benefit of MyBinder installs, the line:
                - -e .

          But no harm in running it, anyway!

          The line with the "- -e ." means:
            . = the current project directory (the repository root in Binder)
            -e = install in editable mode
            The project is installed as a proper Python distribution, using its pyproject.toml
    """
    directory = pathlib.Path(__file__).resolve().parent

    for candidate in (directory, *directory.parents):
        if (candidate / "pyproject.toml").is_file() and \
           (candidate / "life123").is_dir():

            project_root = str(candidate)

            if project_root not in sys.path:
                sys.path.insert(0, project_root)

                if verbose:
                    print(f"Added '{project_root}' to sys.path")

            return

    raise RuntimeError(
        f"Could not locate Life123 project root (starting from {directory})"
    )



def configure_ipynbname_proxy_bypass() -> None:
    """
    Configure urllib to bypass HTTP proxies when communicating
    with the current Jupyter server.

    Needed for notebook-name discovery with ipynbname under MyBinder.
    """
    import os

    # Only needed under JupyterHub (including MyBinder)
    if not os.environ.get("JUPYTERHUB_API_TOKEN"):
        return

    import urllib.request
    from urllib.parse import urlsplit

    from ipynbname import _list_maybe_running_servers

    # Discover the hostnames of the running Jupyter servers
    server_hosts = {
        urlsplit(srv["url"]).hostname
        for srv in _list_maybe_running_servers()
        if srv.get("url")
    }

    server_hosts.discard(None)

    if not server_hosts:
        return

    # Preserve existing proxy exclusions
    no_proxy_entries = {"localhost", "127.0.0.1", "::1"}

    for key in ("NO_PROXY", "no_proxy"):
        no_proxy_entries.update(
            entry.strip()
            for entry in os.environ.get(key, "").split(",")
            if entry.strip()
        )

    no_proxy_entries.update(server_hosts)

    no_proxy = ",".join(sorted(no_proxy_entries))

    os.environ["NO_PROXY"] = no_proxy
    os.environ["no_proxy"] = no_proxy

    # Rebuild urllib's default opener using the updated configuration
    urllib.request.install_opener(urllib.request.build_opener())




####################################################################################################

add_project_root_to_syspath()       # The Life123 project's root folder gets added to sys.path

configure_ipynbname_proxy_bypass()  # It makes notebook-name discovery, thru calls to ipynbname.name(), work on MyBinder
